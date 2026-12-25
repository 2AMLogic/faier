//! faier fork regression test (#69).
//!
//! The self-adjoint eigensolver did not check for non-finite values. NaN or
//! infinite input could give `Ok` with meaningless eigenvalues, or run the QR
//! loop to its iteration limit. It is now reported as
//! `EvdError::NoConvergence`, as the SVD and QZ already do.

use faer::diag::Diag;
use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::evd::{
	ComputeEigenvectors, EvdError, SelfAdjointEvdParams,
	self_adjoint_evd_scratch, tridiagonal_self_adjoint_evd,
};
use faer::traits::ComplexField;
use faer::{Mat, Par, Side, c64};

/// 200 is above the default divide-and-conquer threshold of 128
const SIZES: [usize; 5] = [1, 2, 3, 64, 200];
const BAD: [f64; 3] = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY];

/// a diagonal position (first, middle, last) and, for `n > 1`, off-diagonal
/// positions of the lower triangle
fn positions(n: usize) -> Vec<(usize, usize)> {
	let mut at = vec![(0, 0), (n / 2, n / 2), (n - 1, n - 1)];
	if n > 1 {
		at.extend([(1, 0), (n - 1, 0), (n - 1, n - 2)]);
	}
	at
}

struct Lcg(u64);
impl Lcg {
	fn next(&mut self) -> f64 {
		self.0 = self
			.0
			.wrapping_mul(6364136223846793005)
			.wrapping_add(1442695040888963407);
		((self.0 >> 11) as f64) / ((1u64 << 53) as f64) - 0.5
	}
}

fn real_matrix(n: usize) -> Mat<f64> {
	let mut rng = Lcg(69);
	Mat::from_fn(n, n, |_, _| rng.next())
}

fn cplx_matrix(n: usize) -> Mat<c64> {
	let mut rng = Lcg(70);
	Mat::from_fn(n, n, |i, j| {
		let x = c64::new(rng.next(), rng.next());
		if i == j { c64::new(x.re, 0.0) } else { x }
	})
}

fn check_dense<T: ComplexField>(a: &Mat<T>, what: &str) {
	assert_eq!(
		a.self_adjoint_eigenvalues(Side::Lower).err(),
		Some(EvdError::NoConvergence),
		"values only, {what}"
	);
	assert_eq!(
		a.self_adjoint_eigen(Side::Lower).err(),
		Some(EvdError::NoConvergence),
		"with eigenvectors, {what}"
	);
}

#[test]
fn real_nonfinite_input_is_reported() {
	for n in SIZES {
		// a dense matrix, and a diagonal one that needs no reduction
		let dense = real_matrix(n);
		let diagonal =
			Mat::from_fn(n, n, |i, j| if i == j { dense[(i, i)] } else { 0.0 });
		for base in [&dense, &diagonal] {
			for at in positions(n) {
				for bad in BAD {
					let mut a = base.clone();
					a[at] = bad;
					check_dense(&a, &format!("n = {n}, {bad} at {at:?}"));
				}
			}
		}
	}
}

#[test]
fn complex_nonfinite_input_is_reported() {
	for n in SIZES {
		let dense = cplx_matrix(n);
		let diagonal =
			Mat::from_fn(
				n,
				n,
				|i, j| {
					if i == j { dense[(i, i)] } else { c64::ZERO }
				},
			);
		for base in [&dense, &diagonal] {
			for at in positions(n) {
				for bad in BAD {
					// the imaginary part of the diagonal is ignored
					let mut values = vec![c64::new(bad, 0.0)];
					if at.0 != at.1 {
						values.push(c64::new(0.0, bad));
						values.push(c64::new(bad, bad));
					}
					for value in values {
						let mut a = base.clone();
						a[at] = value;
						check_dense(&a, &format!("n = {n}, {value} at {at:?}"));
					}
				}
			}
		}
	}
}

fn solve_tridiagonal<T: ComplexField>(
	diag: &Diag<T>,
	subdiag: &Diag<T>,
	compute_u: ComputeEigenvectors,
) -> Result<(), EvdError> {
	let n = diag.dim();
	let params = <SelfAdjointEvdParams as faer::Auto<T>>::auto();
	let mut s = Diag::<T>::zeros(n);
	let mut u = Mat::<T>::zeros(n, n);
	tridiagonal_self_adjoint_evd(
		diag.as_ref(),
		subdiag.as_ref(),
		s.as_mut(),
		match compute_u {
			ComputeEigenvectors::Yes => Some(u.as_mut()),
			ComputeEigenvectors::No => None,
		},
		Par::Seq,
		MemStack::new(&mut MemBuffer::new(self_adjoint_evd_scratch::<T>(
			n,
			compute_u,
			Par::Seq,
			params.into(),
		))),
		params.into(),
	)
}

fn check_tridiagonal<T: ComplexField>(one: T, bad_values: &[T]) {
	for n in SIZES {
		let diag = Diag::<T>::full(n, one.clone());
		let subdiag = Diag::<T>::full(n - 1, one.clone());
		for compute_u in [ComputeEigenvectors::No, ComputeEigenvectors::Yes] {
			assert_eq!(solve_tridiagonal(&diag, &subdiag, compute_u), Ok(()));
			for bad in bad_values {
				for i in [0, n / 2, n - 1] {
					let mut diag = diag.clone();
					diag[i] = bad.clone();
					assert_eq!(
						solve_tridiagonal(&diag, &subdiag, compute_u),
						Err(EvdError::NoConvergence),
						"n = {n}, {bad:?} at diag[{i}], {compute_u:?}"
					);
				}
				if n > 1 {
					for i in [0, n - 2] {
						let mut subdiag = subdiag.clone();
						subdiag[i] = bad.clone();
						assert_eq!(
							solve_tridiagonal(&diag, &subdiag, compute_u),
							Err(EvdError::NoConvergence),
							"n = {n}, {bad:?} at subdiag[{i}], {compute_u:?}"
						);
					}
				}
			}
		}
	}
}

#[test]
fn tridiagonal_nonfinite_input_is_reported() {
	check_tridiagonal::<f64>(1.0, &BAD);
	check_tridiagonal::<c64>(
		c64::new(1.0, 0.0),
		&BAD.map(|x| c64::new(x, 0.0)),
	);
}

/// negative control: the strict upper triangle is not read with `Side::Lower`
#[test]
fn nonfinite_strict_upper_triangle_is_ignored() {
	fn check<T: ComplexField>(clean: Mat<T>, bad: T) {
		let n = clean.nrows();
		let mut a = clean.clone();
		a[(0, n - 1)] = bad;

		let expected = clean.self_adjoint_eigenvalues(Side::Lower).unwrap();
		assert_eq!(a.self_adjoint_eigenvalues(Side::Lower).unwrap(), expected);

		let expected = clean.self_adjoint_eigen(Side::Lower).unwrap();
		let actual = a.self_adjoint_eigen(Side::Lower).unwrap();
		for j in 0..n {
			assert_eq!(actual.S()[j], expected.S()[j]);
			for i in 0..n {
				assert_eq!(actual.U()[(i, j)], expected.U()[(i, j)]);
			}
		}
	}

	for n in [2, 3, 64, 200] {
		for bad in BAD {
			check(real_matrix(n), bad);
			check(cplx_matrix(n), c64::new(bad, bad));
		}
	}
}
