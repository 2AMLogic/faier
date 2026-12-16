//! faier fork regression test (2AMLogic/faier#45).
//!
//! The sparse solver wrappers `Lu`, `Llt` and `Qr` have `*_with_par` methods
//! that take the parallelism of one solve as an argument instead of reading
//! the process-wide setting. This checks, through the public API, that:
//!
//! - a factorization taken before the global parallelism setting changes solves
//!   with an explicit `Par` under every setting afterwards: sequential, Rayon
//!   (with the `rayon` feature) and disabled. `get_global_parallelism()` panics
//!   when the setting is disabled, so that case fails on any read of the global
//!   setting;
//! - the result is the known solution and is the same under every setting;
//! - the `Solve` and `SolveLstsq` trait methods still follow the global
//!   setting.
//!
//! The tests change a process-wide setting, so they serialize on a lock and
//! restore the setting on exit.

use std::sync::{Mutex, MutexGuard, PoisonError};

use faer::linalg::solvers::{Solve, SolveLstsq};
use faer::sparse::{SparseColMat, Triplet};
use faer::traits::ComplexField;
use faer::traits::math_utils::{abs, conj, from_f64, max, sub, zero};
use faer::{
	Mat, MatRef, Par, Side, c64, disable_global_parallelism,
	get_global_parallelism, set_global_parallelism,
};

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

	fn below(&mut self, n: usize) -> usize {
		(self.next_u64() % n as u64) as usize
	}
}

static GLOBAL_PARALLELISM_LOCK: Mutex<()> = Mutex::new(());

/// serializes the tests of this file on the process-wide parallelism setting
fn lock_global_parallelism() -> MutexGuard<'static, ()> {
	GLOBAL_PARALLELISM_LOCK
		.lock()
		.unwrap_or_else(PoisonError::into_inner)
}

/// restores the global parallelism setting it was created under when dropped
struct RestoreGlobalParallelism(Par);

impl RestoreGlobalParallelism {
	fn new() -> Self {
		Self(get_global_parallelism())
	}
}

impl Drop for RestoreGlobalParallelism {
	fn drop(&mut self) {
		set_global_parallelism(self.0);
	}
}

/// the global parallelism settings a solve is checked under; `None` is the
/// disabled setting
fn global_settings() -> Vec<(&'static str, Option<Par>)> {
	let mut settings = vec![("sequential", Some(Par::Seq))];
	#[cfg(feature = "rayon")]
	settings.push(("rayon", Some(Par::rayon(0))));
	settings.push(("disabled", None));
	settings
}

fn set_global(setting: Option<Par>) {
	match setting {
		Some(par) => set_global_parallelism(par),
		None => disable_global_parallelism(),
	}
}

type WithPar<'a, T> = Box<dyn Fn(Par, Mat<T>) -> Mat<T> + 'a>;
type ViaTrait<'a, T> = Box<dyn Fn(Mat<T>) -> Mat<T> + 'a>;

/// one solve operation of a wrapper: the dense matrix it inverts, the method
/// that takes an explicit parallelism, and the trait method that reads the
/// global setting
struct Variant<'a, T> {
	name: &'static str,
	operator: Mat<T>,
	with_par: WithPar<'a, T>,
	via_trait: ViaTrait<'a, T>,
}

fn variant<'a, T: ComplexField>(
	name: &'static str,
	operator: Mat<T>,
	with_par: impl Fn(Par, Mat<T>) -> Mat<T> + 'a,
	via_trait: impl Fn(Mat<T>) -> Mat<T> + 'a,
) -> Variant<'a, T> {
	Variant {
		name,
		operator,
		with_par: Box::new(with_par),
		via_trait: Box::new(via_trait),
	}
}

/// applies `f` to the right-hand side and returns it
fn run<T: ComplexField>(
	mut rhs: Mat<T>,
	f: impl FnOnce(&mut Mat<T>),
) -> Mat<T> {
	f(&mut rhs);
	rhs
}

/// an `nrows x ncols` matrix with `nrows >= ncols`, with a banded core plus
/// random long-range entries, whose leading square block is strictly
/// diagonally dominant; so the block is nonsingular and the matrix has full
/// column rank
fn general_matrix<T: ComplexField>(
	nrows: usize,
	ncols: usize,
	rng: &mut Lcg,
	next: &mut impl FnMut(&mut Lcg) -> T,
) -> SparseColMat<usize, T> {
	let mut triplets = Vec::new();
	for j in 0..ncols {
		for i in j.saturating_sub(2)..(j + 3).min(nrows) {
			triplets.push(Triplet::new(i, j, next(rng)));
		}
		for _ in 0..3 {
			triplets.push(Triplet::new(rng.below(nrows), j, next(rng)));
		}
		triplets.push(Triplet::new(j, j, from_f64::<T>(ncols as f64 + 1.0)));
	}
	SparseColMat::try_new_from_triplets(nrows, ncols, &triplets).unwrap()
}

/// a strictly diagonally dominant Hermitian matrix with a positive diagonal,
/// hence positive definite
fn hermitian_matrix<T: ComplexField>(
	n: usize,
	rng: &mut Lcg,
	next: &mut impl FnMut(&mut Lcg) -> T,
) -> SparseColMat<usize, T> {
	let mut triplets = Vec::new();
	for j in 0..n {
		triplets.push(Triplet::new(j, j, from_f64::<T>(n as f64 + 1.0)));
		for i in j + 1..(j + 5).min(n) {
			let value = next(rng);
			let conjugate = conj(&value);
			triplets.push(Triplet::new(i, j, value));
			triplets.push(Triplet::new(j, i, conjugate));
		}
	}
	SparseColMat::try_new_from_triplets(n, n, &triplets).unwrap()
}

/// the largest absolute difference between `actual` and `expected`, relative
/// to the largest absolute entry of `expected`; both have the same shape
fn relative_error<T: ComplexField>(
	actual: MatRef<'_, T>,
	expected: MatRef<'_, T>,
) -> T::Real {
	let mut err = zero::<T::Real>();
	for (actual_col, expected_col) in actual.col_iter().zip(expected.col_iter())
	{
		for (actual, expected) in actual_col.iter().zip(expected_col.iter()) {
			let diff = sub(actual, expected);
			err = max(&err, &abs(&diff));
		}
	}
	err / expected.norm_max()
}

fn assert_same_entries<T: ComplexField>(
	actual: MatRef<'_, T>,
	expected: MatRef<'_, T>,
	what: &str,
) {
	for (j, (actual_col, expected_col)) in
		actual.col_iter().zip(expected.col_iter()).enumerate()
	{
		for (i, (actual, expected)) in
			actual_col.iter().zip(expected_col.iter()).enumerate()
		{
			assert!(actual == expected, "{what}: entry ({i}, {j}) differs");
		}
	}
}

/// for each variant, forms the right-hand side `operator × x` of a known `x`
/// while the global setting is untouched, then checks that solving with the
/// explicit parallelism `par` returns `x` in the top rows of the result under
/// every global setting, with the same result each time. The least-squares
/// solve leaves zero rows below the solution
fn check_explicit_par<T: ComplexField>(
	variants: &[Variant<'_, T>],
	par: Par,
	rng: &mut Lcg,
	next: &mut impl FnMut(&mut Lcg) -> T,
) {
	for variant in variants {
		let x = Mat::from_fn(variant.operator.ncols(), 2, |_, _| next(rng));
		let rhs = &variant.operator * &x;
		let mut results = Vec::new();
		{
			let _restore = RestoreGlobalParallelism::new();
			for (setting, global) in global_settings() {
				set_global(global);
				results.push(((variant.with_par)(par, rhs.clone()), setting));
			}
		}
		let n = x.nrows();
		for (result, setting) in &results {
			assert!(
				relative_error(result.as_ref().subrows(0, n), x.as_ref())
					<= from_f64::<T::Real>(1e-12),
				"{} with {par:?} under the {setting} global setting did not \
				 return the known solution",
				variant.name
			);
			assert_same_entries(
				result.as_ref().subrows(0, n),
				results[0].0.as_ref().subrows(0, n),
				&format!(
					"{} with {par:?} under the {setting} global setting \
					 differs from its result under the {} global setting",
					variant.name, results[0].1
				),
			);
		}
	}
}

/// checks that every variant's trait method, under the sequential global
/// setting, matches its method with the explicit `Par::Seq`
fn check_trait_methods<T: ComplexField>(
	variants: &[Variant<'_, T>],
	rng: &mut Lcg,
	next: &mut impl FnMut(&mut Lcg) -> T,
) {
	for variant in variants {
		let x = Mat::from_fn(variant.operator.ncols(), 1, |_, _| next(rng));
		let rhs = &variant.operator * &x;
		let explicit = (variant.with_par)(Par::Seq, rhs.clone());
		let _restore = RestoreGlobalParallelism::new();
		set_global_parallelism(Par::Seq);
		assert_same_entries(
			(variant.via_trait)(rhs).as_ref(),
			explicit.as_ref(),
			&format!(
				"{} through its trait method differs from its result with \
				 Par::Seq",
				variant.name
			),
		);
	}
}

/// factorizes the three matrices, then checks every solve variant of the
/// three wrappers with the explicit parallelism `par` and with values from
/// `next`
fn check_wrappers<T: ComplexField>(
	par: Par,
	next: &mut impl FnMut(&mut Lcg) -> T,
) {
	let mut rng = Lcg(0x5EED_F00D);
	let nonsymmetric = general_matrix(24, 24, &mut rng, next);
	let hermitian = hermitian_matrix(24, &mut rng, next);
	let rectangular = general_matrix(30, 24, &mut rng, next);

	let lu = nonsymmetric.sp_lu().unwrap();
	let llt = hermitian.sp_cholesky(Side::Lower).unwrap();
	let qr = rectangular.sp_qr().unwrap();

	let lu_dense = nonsymmetric.to_dense();
	let llt_dense = hermitian.to_dense();
	let qr_dense = rectangular.to_dense();

	let variants = [
		variant(
			"Lu::solve_in_place",
			lu_dense.clone(),
			|par, rhs| run(rhs, |rhs| lu.solve_in_place_with_par(par, rhs)),
			|rhs| run(rhs, |rhs| lu.solve_in_place(rhs)),
		),
		variant(
			"Lu::solve_conjugate_in_place",
			lu_dense.conjugate().to_owned(),
			|par, rhs| {
				run(rhs, |rhs| lu.solve_conjugate_in_place_with_par(par, rhs))
			},
			|rhs| run(rhs, |rhs| lu.solve_conjugate_in_place(rhs)),
		),
		variant(
			"Lu::solve_transpose_in_place",
			lu_dense.transpose().to_owned(),
			|par, rhs| {
				run(rhs, |rhs| lu.solve_transpose_in_place_with_par(par, rhs))
			},
			|rhs| run(rhs, |rhs| lu.solve_transpose_in_place(rhs)),
		),
		variant(
			"Lu::solve_adjoint_in_place",
			lu_dense.adjoint().to_owned(),
			|par, rhs| {
				run(rhs, |rhs| lu.solve_adjoint_in_place_with_par(par, rhs))
			},
			|rhs| run(rhs, |rhs| lu.solve_adjoint_in_place(rhs)),
		),
		variant(
			"Llt::solve_in_place",
			llt_dense.clone(),
			|par, rhs| run(rhs, |rhs| llt.solve_in_place_with_par(par, rhs)),
			|rhs| run(rhs, |rhs| llt.solve_in_place(rhs)),
		),
		variant(
			"Llt::solve_conjugate_in_place",
			llt_dense.conjugate().to_owned(),
			|par, rhs| {
				run(rhs, |rhs| llt.solve_conjugate_in_place_with_par(par, rhs))
			},
			|rhs| run(rhs, |rhs| llt.solve_conjugate_in_place(rhs)),
		),
		variant(
			"Llt::solve_transpose_in_place",
			llt_dense.transpose().to_owned(),
			|par, rhs| {
				run(rhs, |rhs| llt.solve_transpose_in_place_with_par(par, rhs))
			},
			|rhs| run(rhs, |rhs| llt.solve_transpose_in_place(rhs)),
		),
		variant(
			"Llt::solve_adjoint_in_place",
			llt_dense.adjoint().to_owned(),
			|par, rhs| {
				run(rhs, |rhs| llt.solve_adjoint_in_place_with_par(par, rhs))
			},
			|rhs| run(rhs, |rhs| llt.solve_adjoint_in_place(rhs)),
		),
		variant(
			"Qr::solve_in_place",
			qr_dense.clone(),
			|par, rhs| run(rhs, |rhs| qr.solve_in_place_with_par(par, rhs)),
			|rhs| run(rhs, |rhs| qr.solve_lstsq_in_place(rhs)),
		),
		variant(
			"Qr::solve_conjugate_in_place",
			qr_dense.conjugate().to_owned(),
			|par, rhs| {
				run(rhs, |rhs| qr.solve_conjugate_in_place_with_par(par, rhs))
			},
			|rhs| run(rhs, |rhs| qr.solve_conjugate_lstsq_in_place(rhs)),
		),
	];

	check_explicit_par(&variants, par, &mut rng, next);
	check_trait_methods(&variants, &mut rng, next);
}

#[test]
fn solves_with_an_explicit_par_ignore_the_global_parallelism() {
	let _lock = lock_global_parallelism();
	check_wrappers(Par::Seq, &mut |rng| from_f64::<f64>(rng.next_f64()));
	check_wrappers(Par::Seq, &mut |rng| {
		c64::new(rng.next_f64(), rng.next_f64())
	});
}

#[test]
#[cfg(feature = "rayon")]
fn solves_with_an_explicit_rayon_par_ignore_the_global_parallelism() {
	let _lock = lock_global_parallelism();
	check_wrappers(Par::rayon(1), &mut |rng| from_f64::<f64>(rng.next_f64()));
}

#[test]
#[should_panic(expected = "Global parallelism is disabled.")]
fn trait_solve_panics_when_the_global_parallelism_is_disabled() {
	let _lock = lock_global_parallelism();
	let mut rng = Lcg(0x5EED_F00D);
	let mut next = |rng: &mut Lcg| from_f64::<f64>(rng.next_f64());
	let lu = general_matrix(12, 12, &mut rng, &mut next).sp_lu().unwrap();
	let mut rhs = Mat::from_fn(12, 1, |_, _| next(&mut rng));
	let _restore = RestoreGlobalParallelism::new();
	disable_global_parallelism();
	lu.solve_in_place(&mut rhs);
}

#[test]
#[should_panic(expected = "doesn't support solve_transpose")]
fn qr_transpose_solve_is_still_unsupported() {
	let _lock = lock_global_parallelism();
	let mut rng = Lcg(0x5EED_F00D);
	let mut next = |rng: &mut Lcg| from_f64::<f64>(rng.next_f64());
	let qr = general_matrix(12, 12, &mut rng, &mut next).sp_qr().unwrap();
	let mut rhs = Mat::<f64>::zeros(12, 1);
	qr.solve_transpose_in_place(&mut rhs);
}
