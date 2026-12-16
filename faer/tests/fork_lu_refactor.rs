//! faier fork regression test (2AMLogic/capsaicin#82).
//!
//! `faer::sparse::linalg::lu::SymbolicLu::factorize_numeric_lu` selects its
//! row pivots from the numeric values, so a refactorization whose new values
//! pivot differently can fill in more than the previous one and grow the
//! private storage of the factors. `SymbolicLu::refactorize_numeric_lu` reuses
//! the row pivots of the previous factorization instead, which keeps the
//! pattern of the factors (and so their storage) unchanged. This checks,
//! through the public API and a counting global allocator, that:
//!
//! - on the simplicial path, a refactorization with changed values that fresh
//!   pivoting would pivot differently allocates nothing (reallocations
//!   included) and still solves the changed system;
//! - zero pivots, pivots below tolerance, and overflow are reported, and the
//!   caller can fall back to `factorize_numeric_lu` with the same storage;
//! - the refactor agrees with a fresh factorization on random real and complex
//!   matrices;
//! - the supernodal path re-pivots like `factorize_numeric_lu`, as documented.

#![allow(non_snake_case)]

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;

use faer::dyn_stack::{MemBuffer, MemStack};
use faer::perm::PermRef;
use faer::sparse::linalg::SupernodalThreshold;
use faer::sparse::linalg::lu::{
	LuColOrdering, LuRef, LuRefactorError, LuSymbolicParams, NumericLu,
	SymbolicLu, factorize_symbolic_lu,
};
use faer::sparse::{
	SparseColMat, SparseColMatRef, SymbolicSparseColMatRef, Triplet,
};
use faer::traits::ComplexField;
use faer::traits::ext::ComplexFieldExt;
use faer::{Conj, Mat, Par, Unbind, c64};

thread_local! {
	static ALLOCATED: Cell<usize> = const { Cell::new(0) };
	static REALLOCATED: Cell<usize> = const { Cell::new(0) };
	static CALLS: Cell<usize> = const { Cell::new(0) };
	static COUNTING: Cell<bool> = const { Cell::new(false) };
}

/// what the allocator did on the calling thread while counting was enabled
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
struct Allocations {
	/// bytes requested by allocations
	bytes: usize,
	/// new sizes of the reallocations
	reallocated_bytes: usize,
	/// allocations and reallocations
	calls: usize,
}

/// system allocator that counts the allocations and reallocations of the
/// calling thread while counting is enabled
struct Counting;

unsafe impl GlobalAlloc for Counting {
	unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
		if COUNTING.with(|c| c.get()) {
			ALLOCATED.with(|b| b.set(b.get() + layout.size()));
			CALLS.with(|c| c.set(c.get() + 1));
		}
		System.alloc(layout)
	}

	unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
		System.dealloc(ptr, layout)
	}

	unsafe fn realloc(
		&self,
		ptr: *mut u8,
		layout: Layout,
		new_size: usize,
	) -> *mut u8 {
		if COUNTING.with(|c| c.get()) {
			REALLOCATED.with(|b| b.set(b.get() + new_size));
			CALLS.with(|c| c.set(c.get() + 1));
		}
		System.realloc(ptr, layout, new_size)
	}
}

#[global_allocator]
static ALLOCATOR: Counting = Counting;

/// runs `f` and reports what it allocated
fn measure<R>(f: impl FnOnce() -> R) -> (R, Allocations) {
	ALLOCATED.with(|b| b.set(0));
	REALLOCATED.with(|b| b.set(0));
	CALLS.with(|c| c.set(0));
	COUNTING.with(|c| c.set(true));
	let out = f();
	COUNTING.with(|c| c.set(false));
	(
		out,
		Allocations {
			bytes: ALLOCATED.with(|b| b.get()),
			reallocated_bytes: REALLOCATED.with(|b| b.get()),
			calls: CALLS.with(|c| c.get()),
		},
	)
}

#[test]
fn counting_allocator_sees_allocations_and_reallocation() {
	let (_, nothing) = measure(|| 0);
	assert_eq!(nothing, Allocations::default());

	let (_, allocated) = measure(|| Vec::<u8>::with_capacity(1 << 10));
	assert_eq!(
		allocated,
		Allocations {
			bytes: 1 << 10,
			reallocated_bytes: 0,
			calls: 1,
		}
	);

	// a vector that outgrows its capacity is reallocated, which the original
	// report of this issue was about
	let (_, grown) = measure(|| {
		let mut v = vec![0u8; 8];
		v.resize(1 << 12, 0);
	});
	assert!(grown.bytes > 0);
	assert!(grown.reallocated_bytes > 0);
	assert!(grown.calls >= 2);
}

/// the $4 \times 4$ matrix of the capsaicin#82 review, in CSC
const COL_PTR: [usize; 5] = [0, 2, 5, 7, 10];
const ROW_IDX: [usize; 10] = [0, 1, 1, 2, 3, 2, 3, 1, 2, 3];
const INITIAL: [f64; 10] =
	[64.0, 3.0, 64.0, 1.0, 1.0, 64.0, 2.0, 2.0, 1.0, 64.0];
const CHANGED: [f64; 10] = [
	156.0, 241.0, 444.0, 889.0, 513.0, 923.0, 743.0, 42.0, 983.0, 232.0,
];

fn fixture(values: &[f64; 10]) -> SparseColMatRef<'_, usize, f64> {
	SparseColMatRef::new(
		SymbolicSparseColMatRef::new_checked(4, 4, &COL_PTR, None, &ROW_IDX),
		values.as_slice(),
	)
}

fn analyze(
	structure: SparseColMatRef<'_, usize, f64>,
	threshold: SupernodalThreshold,
) -> SymbolicLu<usize> {
	factorize_symbolic_lu(
		structure.symbolic(),
		LuColOrdering::Colamd,
		LuSymbolicParams {
			supernodal_flop_ratio_threshold: threshold,
			..Default::default()
		},
	)
	.unwrap()
}

fn row_perm<T: ComplexField>(lu: LuRef<'_, usize, T>) -> Vec<usize> {
	lu.row_perm()
		.arrays()
		.0
		.iter()
		.map(|x| x.unbound())
		.collect()
}

/// maximum accepted relative residual of a solve, $\frac{\|A x -
/// \text{rhs}\|_{\max}}{n \max|A| \|x\|_{\max} + \|\text{rhs}\|_{\max}}$
const RESIDUAL_TOL: f64 = 1e-12;

/// solves `A x = rhs` (or $A^\top x = \text{rhs}$) with `lu`, and returns
/// $\frac{\|A x - \text{rhs}\|_{\max}}{n \max|A| \|x\|_{\max} +
/// \|\text{rhs}\|_{\max}}$, the residual relative to the size of the terms that
/// were summed
fn relative_residual<T: ComplexField<Real = f64>>(
	symbolic: &SymbolicLu<usize>,
	A: SparseColMatRef<'_, usize, T>,
	lu: LuRef<'_, usize, T>,
	rhs: &Mat<T>,
	transpose: bool,
) -> f64 {
	let mut x = rhs.clone();
	let req = if transpose {
		symbolic.solve_transpose_in_place_scratch::<T>(rhs.ncols(), Par::Seq)
	} else {
		symbolic.solve_in_place_scratch::<T>(rhs.ncols(), Par::Seq)
	};
	let mut mem = MemBuffer::new(req);
	let mut stack = MemStack::new(&mut mem);
	let a = if transpose {
		lu.solve_transpose_in_place_with_conj(
			Conj::No,
			x.as_mut(),
			Par::Seq,
			&mut stack,
		);
		A.transpose() * &x
	} else {
		lu.solve_in_place_with_conj(Conj::No, x.as_mut(), Par::Seq, &mut stack);
		A * &x
	};
	// `n max|A| max|x|` bounds every entry of $|A| |x|$ from above
	let a_max = A.val().iter().fold(0.0f64, |m, v| m.max(v.abs()));
	let scale = (A.nrows() as f64) * a_max * x.norm_max() + rhs.norm_max();
	(&a - rhs).norm_max() / scale
}

/// the report of capsaicin#82: symbolic analysis, an initial factorization
/// and a warm-up with the same values, then a refactorization whose new
/// values pivot differently
#[test]
fn refactor_with_changed_pivots_allocates_nothing() {
	let a0 = fixture(&INITIAL);
	let a1 = fixture(&CHANGED);
	let symbolic = analyze(a0, SupernodalThreshold::AUTO);
	// the refactor that reuses the row pivots without allocating is the
	// simplicial one
	assert!(symbolic.is_simplicial());

	// everything the refactor needs is prepared here: the symbolic analysis,
	// the numeric storage, the scratch, and the row pivots it reuses
	let rhs = Mat::from_fn(4, 3, |i, j| (i + 1) as f64 + 10.0 * j as f64);
	let mut numeric = NumericLu::new();
	let mut mem = MemBuffer::new(
		symbolic
			.factorize_numeric_lu_scratch::<f64>(Par::Seq, Default::default()),
	);
	let mut stack = MemStack::new(&mut mem);
	let lu = symbolic
		.factorize_numeric_lu(
			&mut numeric,
			a0,
			Par::Seq,
			&mut stack,
			Default::default(),
		)
		.unwrap();
	let initial_perm = row_perm(lu);
	assert_eq!(initial_perm, vec![0, 1, 3, 2]);
	// warm-up with the same values
	let lu = symbolic
		.factorize_numeric_lu(
			&mut numeric,
			a0,
			Par::Seq,
			&mut stack,
			Default::default(),
		)
		.unwrap();
	assert_eq!(row_perm(lu), initial_perm);

	let pivot_tol = 0.1;
	let (lu, allocated) = measure(|| {
		symbolic
			.refactorize_numeric_lu(
				&mut numeric,
				a1,
				pivot_tol,
				Par::Seq,
				&mut stack,
				Default::default(),
			)
			.unwrap()
	});
	assert_eq!(
		allocated,
		Allocations::default(),
		"the refactorization allocated"
	);
	assert_eq!(row_perm(lu), initial_perm);

	// the factors solve the changed system
	assert!(relative_residual(&symbolic, a1, lu, &rhs, false) < RESIDUAL_TOL);
	assert!(relative_residual(&symbolic, a1, lu, &rhs, true) < RESIDUAL_TOL);

	// outside the measured interval: pivoting from scratch selects a
	// different row permutation for the changed values, which is what makes
	// `factorize_numeric_lu` change the pattern of the factors
	let mut fresh = NumericLu::new();
	let lu = symbolic
		.factorize_numeric_lu(
			&mut fresh,
			a1,
			Par::Seq,
			&mut stack,
			Default::default(),
		)
		.unwrap();
	assert_ne!(row_perm(lu), initial_perm);
	assert_eq!(row_perm(lu), vec![1, 2, 3, 0]);
	assert!(relative_residual(&symbolic, a1, lu, &rhs, false) < RESIDUAL_TOL);
}

/// `INITIAL` with a first column whose entry in the row of the first pivot
/// is `a00`, the other one being 5: the first pivot is reused only if `a00`
/// is large enough
fn with_first_entry(a00: f64) -> [f64; 10] {
	let mut values = INITIAL;
	values[0] = a00;
	values[1] = 5.0;
	values
}

#[test]
fn refactor_reports_an_unacceptable_reused_pivot() {
	let a0 = fixture(&INITIAL);
	// the entry that was the pivot of the first step is now tiny next to the
	// other entry of its column
	let tiny = with_first_entry(1e-9);
	let a1 = fixture(&tiny);

	let symbolic = analyze(a0, SupernodalThreshold::AUTO);
	let rhs = Mat::from_fn(4, 1, |i, _| (i + 1) as f64);
	let mut numeric = NumericLu::new();
	let mut mem = MemBuffer::new(
		symbolic
			.factorize_numeric_lu_scratch::<f64>(Par::Seq, Default::default()),
	);
	let stack = MemStack::new(&mut mem);
	let lu = symbolic
		.factorize_numeric_lu(
			&mut numeric,
			a0,
			Par::Seq,
			stack,
			Default::default(),
		)
		.unwrap();
	let initial_perm = row_perm(lu);

	// a zero tolerance accepts this small pivot
	let lu = symbolic
		.refactorize_numeric_lu(
			&mut numeric,
			a1,
			0.0,
			Par::Seq,
			stack,
			Default::default(),
		)
		.unwrap();
	assert_eq!(row_perm(lu), initial_perm);

	// the reused pivot of the first step is 1e-9 where its column holds 5
	let err = symbolic
		.refactorize_numeric_lu(
			&mut numeric,
			a1,
			0.1,
			Par::Seq,
			stack,
			Default::default(),
		)
		.unwrap_err();
	assert!(matches!(
		err,
		LuRefactorError::UnacceptablePivot { index: 0 }
	));

	let exposes_factors =
		std::panic::catch_unwind(|| LuRef::new_unchecked(&symbolic, &numeric));
	assert!(exposes_factors.is_err(), "partial factors are accessible");

	// fall back immediately using the same storage and scratch
	let lu = symbolic
		.factorize_numeric_lu(
			&mut numeric,
			a1,
			Par::Seq,
			stack,
			Default::default(),
		)
		.unwrap();
	assert_ne!(row_perm(lu), initial_perm);
	assert_eq!(row_perm(lu)[0], 1);
	let (fwd, inv) = lu.row_perm().arrays();
	PermRef::new_checked(fwd, inv, 4);
	assert!(relative_residual(&symbolic, a1, lu, &rhs, false) < RESIDUAL_TOL);

	// and those pivots suit the new values, so the refactor works again
	let lu = symbolic
		.refactorize_numeric_lu(
			&mut numeric,
			a1,
			0.1,
			Par::Seq,
			stack,
			Default::default(),
		)
		.unwrap();
	assert_eq!(row_perm(lu)[0], 1);
	assert!(relative_residual(&symbolic, a1, lu, &rhs, false) < RESIDUAL_TOL);
}

#[test]
fn refactor_reports_a_zero_reused_pivot() {
	let a0 = fixture(&INITIAL);
	let zero = with_first_entry(0.0);
	let a1 = fixture(&zero);

	let symbolic = analyze(a0, SupernodalThreshold::AUTO);
	let mut numeric = NumericLu::new();
	let mut mem = MemBuffer::new(
		symbolic
			.factorize_numeric_lu_scratch::<f64>(Par::Seq, Default::default()),
	);
	let stack = MemStack::new(&mut mem);

	// whatever the tolerance, a zero pivot is reported rather than divided by
	for pivot_tol in [0.0, 0.1] {
		let lu = symbolic
			.factorize_numeric_lu(
				&mut numeric,
				a0,
				Par::Seq,
				stack,
				Default::default(),
			)
			.unwrap();
		assert_eq!(row_perm(lu)[0], 0);

		let err = symbolic
			.refactorize_numeric_lu(
				&mut numeric,
				a1,
				pivot_tol,
				Par::Seq,
				stack,
				Default::default(),
			)
			.unwrap_err();
		assert!(matches!(
			err,
			LuRefactorError::UnacceptablePivot { index: 0 }
		));
	}
	let lu = symbolic
		.factorize_numeric_lu(
			&mut numeric,
			a1,
			Par::Seq,
			stack,
			Default::default(),
		)
		.unwrap();
	assert_eq!(row_perm(lu)[0], 1);
}

#[test]
fn refactor_rejects_a_pivot_that_overflows_during_elimination() {
	check_rejected_finite_refactor(
		&[5e307, 1e308, 1e308, 3e307],
		0.1,
		1,
		[5e307, 3.2e307],
		[0.2, 0.4],
	);
}

#[test]
fn refactor_rejects_a_pivot_whose_reciprocal_overflows() {
	check_rejected_finite_refactor(
		&[5e-309, 1e-308, 0.0, 1.0],
		0.1,
		0,
		[5e-309, 1e-308],
		[1.0, 0.0],
	);
}

#[test]
fn refactor_rejects_a_nonfinite_multiplier_with_a_finite_reciprocal() {
	check_rejected_finite_refactor(
		&[1e-150, 1e160, 1.0, 1.0],
		0.0,
		0,
		[1.0, 1.0],
		[0.0, 1.0],
	);
}

fn check_rejected_finite_refactor(
	values: &[f64; 4],
	pivot_tol: f64,
	rejected_step: usize,
	rhs: [f64; 2],
	expected: [f64; 2],
) {
	let pattern = SymbolicSparseColMatRef::new_checked(
		2,
		2,
		&[0, 2, 4],
		None,
		&[0, 1, 0, 1],
	);
	let initial = SparseColMatRef::new(pattern, &[2.0, 1.0, 1.0, 2.0]);
	let changed = SparseColMatRef::new(pattern, values);
	let symbolic = factorize_symbolic_lu(
		pattern,
		LuColOrdering::Identity,
		LuSymbolicParams {
			supernodal_flop_ratio_threshold:
				SupernodalThreshold::FORCE_SIMPLICIAL,
			..Default::default()
		},
	)
	.unwrap();
	let mut numeric = NumericLu::new();
	let mut mem = MemBuffer::new(
		symbolic
			.factorize_numeric_lu_scratch::<f64>(Par::Seq, Default::default()),
	);
	let stack = MemStack::new(&mut mem);
	let lu = symbolic
		.factorize_numeric_lu(
			&mut numeric,
			initial,
			Par::Seq,
			stack,
			Default::default(),
		)
		.unwrap();
	assert_eq!(row_perm(lu), [0, 1]);

	let err = symbolic
		.refactorize_numeric_lu(
			&mut numeric,
			changed,
			pivot_tol,
			Par::Seq,
			stack,
			Default::default(),
		)
		.unwrap_err();
	assert!(matches!(
		err,
		LuRefactorError::UnacceptablePivot { index } if index == rejected_step
	));

	let lu = symbolic
		.factorize_numeric_lu(
			&mut numeric,
			changed,
			Par::Seq,
			stack,
			Default::default(),
		)
		.unwrap();
	assert_eq!(row_perm(lu), [1, 0]);
	let mut solution = Mat::from_fn(2, 1, |i, _| rhs[i]);
	let mut solve_mem =
		MemBuffer::new(symbolic.solve_in_place_scratch::<f64>(1, Par::Seq));
	lu.solve_in_place_with_conj(
		Conj::No,
		solution.as_mut(),
		Par::Seq,
		MemStack::new(&mut solve_mem),
	);
	for i in 0..2 {
		assert!((solution[(i, 0)] - expected[i]).abs() < RESIDUAL_TOL);
	}
}

/// small deterministic LCG so the test needs no rng dependency
struct Lcg(u64);
impl Lcg {
	fn next_u64(&mut self) -> u64 {
		self.0 = self
			.0
			.wrapping_mul(6364136223846793005)
			.wrapping_add(1442695040888963407);
		self.0 >> 33
	}

	/// uniform in [-1, 1)
	fn next_f64(&mut self) -> f64 {
		(self.next_u64() as f64 / (1u64 << 31) as f64) * 2.0 - 1.0
	}
}

/// positions of a structurally unsymmetric `n x n` matrix: a 2D grid stencil
/// with unsymmetric couplings, plus long-range entries so that pivoting is
/// not trivial
fn pattern(nx: usize, ny: usize) -> (usize, Vec<(usize, usize)>) {
	let n = nx * ny;
	let mut rng = Lcg(0x5EED_F00D);
	let mut entries = Vec::new();
	for y in 0..ny {
		for x in 0..nx {
			let i = y * nx + x;
			entries.push((i, i));
			if x + 1 < nx {
				entries.push((i, i + 1));
			}
			if y + 1 < ny {
				entries.push((i, i + nx));
			}
			// only some of the transposed couplings
			if x > 0 && i % 3 != 0 {
				entries.push((i, i - 1));
			}
			if y > 0 && i % 2 == 0 {
				entries.push((i, i - nx));
			}
		}
	}
	for _ in 0..n {
		let i = (rng.next_u64() % n as u64) as usize;
		let j = (rng.next_u64() % n as u64) as usize;
		if i != j {
			entries.push((i, j));
		}
	}
	(n, entries)
}

/// random values on `entries`: off-diagonal entries whose real and imaginary
/// parts are uniform in $[-1, 1)$, and diagonal entries of magnitude in
/// $[0.25, 0.75)$ with a random sign, so that the matrix is generically well
/// conditioned while the pivots that partial pivoting selects depend on the
/// values. `convert` builds a value from its real and imaginary parts.
fn values<T: ComplexField>(
	entries: &[(usize, usize)],
	rng: &mut Lcg,
	convert: &mut impl FnMut(f64, f64) -> T,
) -> Vec<T> {
	entries
		.iter()
		.map(|&(i, j)| {
			if i == j {
				let magnitude = 0.25 + 0.5 * rng.next_f64().abs();
				let sign = if rng.next_u64() % 2 == 0 {
					magnitude
				} else {
					-magnitude
				};
				convert(sign, 0.0)
			} else {
				convert(rng.next_f64(), rng.next_f64())
			}
		})
		.collect()
}

fn check_random_matrices<T: ComplexField<Real = f64>>(
	convert: &mut impl FnMut(f64, f64) -> T,
) {
	let mut rng = Lcg(0x5EED_F00D);
	let (n, entries) = pattern(12, 10);
	let to_matrix = |val: &[T]| {
		let triplets = entries
			.iter()
			.zip(val.iter().cloned())
			.map(|(&(i, j), v)| Triplet::new(i, j, v))
			.collect::<Vec<_>>();
		SparseColMat::try_new_from_triplets(n, n, &triplets).unwrap()
	};

	let a0 = to_matrix(&values(&entries, &mut rng, convert));
	let symbolic = factorize_symbolic_lu(
		a0.symbolic(),
		LuColOrdering::Colamd,
		LuSymbolicParams {
			supernodal_flop_ratio_threshold:
				SupernodalThreshold::FORCE_SIMPLICIAL,
			..Default::default()
		},
	)
	.unwrap();
	assert!(symbolic.is_simplicial());

	let mut numeric = NumericLu::new();
	let mut mem = MemBuffer::new(
		symbolic
			.factorize_numeric_lu_scratch::<T>(Par::Seq, Default::default()),
	);
	let mut stack = MemStack::new(&mut mem);
	let lu = symbolic
		.factorize_numeric_lu(
			&mut numeric,
			a0.as_ref(),
			Par::Seq,
			&mut stack,
			Default::default(),
		)
		.unwrap();
	// the pivots the next refactorization reuses: those of the factorization
	// currently stored in `numeric`
	let mut expected_perm = row_perm(lu);

	let mut reused = 0;
	// draws whose values make fresh pivoting select other row pivots than
	// the ones of the initial factorization
	let mut changed_pivots = 0;
	let pivot_tol = 0.001;
	for _ in 0..20 {
		let a = to_matrix(&values(&entries, &mut rng, convert));
		let rhs = Mat::<T>::from_fn(n, 2, |_, _| {
			convert(rng.next_f64(), rng.next_f64())
		});
		let (lu, allocated) = measure(|| {
			symbolic.refactorize_numeric_lu(
				&mut numeric,
				a.as_ref(),
				pivot_tol,
				Par::Seq,
				&mut stack,
				Default::default(),
			)
		});
		// whether the pivots were reused or not, nothing was allocated
		assert_eq!(allocated, Allocations::default());

		match lu {
			Ok(lu) => {
				reused += 1;
				assert_eq!(row_perm(lu), expected_perm);
			},
			Err(LuRefactorError::UnacceptablePivot { .. }) => {
				let lu = symbolic
					.factorize_numeric_lu(
						&mut numeric,
						a.as_ref(),
						Par::Seq,
						&mut stack,
						Default::default(),
					)
					.unwrap();
				expected_perm = row_perm(lu);
			},
			Err(err) => panic!("{err}"),
		}
		let lu = LuRef::new_unchecked(&symbolic, &numeric);
		assert!(
			relative_residual(&symbolic, a.as_ref(), lu, &rhs, false)
				< RESIDUAL_TOL
		);
		assert!(
			relative_residual(&symbolic, a.as_ref(), lu, &rhs, true)
				< RESIDUAL_TOL
		);

		let mut fresh = NumericLu::new();
		let lu = symbolic
			.factorize_numeric_lu(
				&mut fresh,
				a.as_ref(),
				Par::Seq,
				&mut stack,
				Default::default(),
			)
			.unwrap();
		changed_pivots += (row_perm(lu) != expected_perm) as usize;
	}
	assert!(reused > 0, "the random draws never kept their pivots");
	assert!(
		changed_pivots > 0,
		"the random draws never changed the pivots"
	);
}

#[test]
fn refactor_agrees_with_fresh_factorization_on_random_real_matrices() {
	check_random_matrices::<f64>(&mut |re, _| re);
}

#[test]
fn refactor_agrees_with_fresh_factorization_on_random_complex_matrices() {
	check_random_matrices::<c64>(&mut |re, im| c64::new(re, im));
}

/// the supernodal factorization cannot reuse the row pivots: the refactor
/// behaves like `factorize_numeric_lu`, pivoting from scratch
#[test]
fn refactor_on_supernodal_path_pivots_like_factorize_numeric_lu() {
	let a0 = fixture(&INITIAL);
	let a1 = fixture(&CHANGED);
	let tiny = with_first_entry(1e-9);
	let a_tiny = fixture(&tiny);

	let symbolic = analyze(a0, SupernodalThreshold::FORCE_SUPERNODAL);
	assert!(!symbolic.is_simplicial());
	let rhs = Mat::from_fn(4, 2, |i, j| (i + 1) as f64 + 10.0 * j as f64);
	let mut numeric = NumericLu::new();
	let mut mem = MemBuffer::new(
		symbolic
			.factorize_numeric_lu_scratch::<f64>(Par::Seq, Default::default()),
	);
	let mut stack = MemStack::new(&mut mem);
	let lu = symbolic
		.factorize_numeric_lu(
			&mut numeric,
			a0,
			Par::Seq,
			&mut stack,
			Default::default(),
		)
		.unwrap();
	let initial_perm = row_perm(lu);

	// new pivots are selected, so even the tiny one is never reused: the
	// other row of the first column becomes the first pivot
	for a in [a1, a_tiny] {
		let lu = symbolic
			.refactorize_numeric_lu(
				&mut numeric,
				a,
				0.1,
				Par::Seq,
				&mut stack,
				Default::default(),
			)
			.unwrap();
		assert_ne!(row_perm(lu), initial_perm);
		assert_eq!(row_perm(lu)[0], 1);
		assert!(
			relative_residual(&symbolic, a, lu, &rhs, false) < RESIDUAL_TOL
		);
	}
}

#[test]
#[should_panic(
	expected = "refactorize_numeric_lu: numeric holds no factorization"
)]
fn refactor_requires_a_prepared_numeric() {
	let a0 = fixture(&INITIAL);
	let symbolic = analyze(a0, SupernodalThreshold::AUTO);
	let mut numeric = NumericLu::new();
	let mut mem = MemBuffer::new(
		symbolic
			.factorize_numeric_lu_scratch::<f64>(Par::Seq, Default::default()),
	);
	let mut stack = MemStack::new(&mut mem);
	let _ = symbolic.refactorize_numeric_lu(
		&mut numeric,
		a0,
		0.1,
		Par::Seq,
		&mut stack,
		Default::default(),
	);
}

#[test]
#[should_panic(
	expected = "reused row pivots: row 0 is the pivot of steps 0 and 1"
)]
fn low_level_refactor_rejects_a_duplicate_pivot() {
	low_level_refactor_with_pivots(&[0, 0, 1, 2]);
}

#[test]
#[should_panic(expected = "reused row pivots: row 4 is out of range")]
fn low_level_refactor_rejects_an_out_of_range_pivot() {
	low_level_refactor_with_pivots(&[0, 1, 2, 4]);
}

fn low_level_refactor_with_pivots(row_perm: &[usize]) {
	use faer::sparse::linalg::lu::simplicial::{
		self, SimplicialLu, factorize_simplicial_numeric_lu_scratch,
	};
	let a0 = fixture(&INITIAL);
	let mut row_perm = row_perm.to_vec();
	let mut row_perm_inv = vec![0usize; 4];
	let mut lu = SimplicialLu::new();
	let identity = [0usize, 1, 2, 3];
	let mut mem = MemBuffer::new(factorize_simplicial_numeric_lu_scratch::<
		usize,
		f64,
	>(4, 4));
	let mut stack = MemStack::new(&mut mem);
	let _ = simplicial::refactorize_simplicial_numeric_lu(
		&mut row_perm,
		&mut row_perm_inv,
		&mut lu,
		a0,
		PermRef::new_checked(&identity, &identity, 4),
		0.1,
		&mut stack,
	);
}
