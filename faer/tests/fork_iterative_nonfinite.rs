//! Regression tests for matrix-free solvers on non-finite residuals (#80).

use faer::dyn_stack::{MemBuffer, MemStack};
use faer::matrix_free::bicgstab::{
	BicgError, BicgInfo, BicgParams, bicgstab, bicgstab_scratch,
};
use faer::matrix_free::conjugate_gradient::{
	CgError, CgParams, conjugate_gradient, conjugate_gradient_scratch,
};
use faer::matrix_free::lsmr::{
	LsmrError, LsmrInfo, LsmrParams, lsmr, lsmr_scratch,
};
use faer::matrix_free::{IdentityPrecond, InitialGuessStatus};
use faer::traits::ComplexField;
use faer::{Mat, MatRef, Par, c64, mat};

const GUESSES: [InitialGuessStatus; 2] =
	[InitialGuessStatus::Zero, InitialGuessStatus::MaybeNonZero];

// Keep the default iteration budget. A regression fails on the next callback.
fn bounded_callback<T>(limit: usize) -> impl FnMut(MatRef<'_, T>) {
	let mut calls = 0;
	move |_| {
		calls += 1;
		assert!(
			calls <= limit,
			"solver reached callback {calls} (limit {limit})"
		);
	}
}

fn run_bicgstab<T: ComplexField<Real = f64>>(
	a: &Mat<T>,
	b: &Mat<T>,
	x: &mut Mat<T>,
	initial_guess: InitialGuessStatus,
	limit: usize,
) -> Result<BicgInfo<f64>, BicgError<f64>> {
	let id = IdentityPrecond { dim: a.ncols() };
	let req = bicgstab_scratch(id, id, a.as_ref(), b.ncols(), Par::Seq);
	bicgstab(
		x.as_mut(),
		id,
		id,
		a.as_ref(),
		b.as_ref(),
		BicgParams {
			initial_guess,
			..Default::default()
		},
		bounded_callback(limit),
		Par::Seq,
		MemStack::new(&mut MemBuffer::new(req)),
	)
}

fn run_lsmr<T: ComplexField<Real = f64>>(
	a: &Mat<T>,
	b: &Mat<T>,
	x: &mut Mat<T>,
	initial_guess: InitialGuessStatus,
	limit: usize,
) -> Result<LsmrInfo<f64>, LsmrError<f64>> {
	let id = IdentityPrecond { dim: a.ncols() };
	let req = lsmr_scratch(id, a.as_ref(), b.ncols(), Par::Seq);
	lsmr(
		x.as_mut(),
		id,
		a.as_ref(),
		b.as_ref(),
		LsmrParams {
			initial_guess,
			..Default::default()
		},
		bounded_callback(limit),
		Par::Seq,
		MemStack::new(&mut MemBuffer::new(req)),
	)
}

fn nonfinite_systems<T: ComplexField<Real = f64> + From<f64> + Copy>(
	nan: T,
	inf: T,
	check: impl Fn(&Mat<T>, &Mat<T>, InitialGuessStatus),
) {
	let a = mat![[T::from(4.0), T::from(1.0)], [T::from(1.0), T::from(3.0)]];
	let b = mat![[T::from(1.0)], [T::from(2.0)]];
	for guess in GUESSES {
		for bad in [nan, inf] {
			let mut bad_b = b.clone();
			bad_b[(1, 0)] = bad;
			check(&a, &bad_b, guess);

			let mut bad_a = a.clone();
			bad_a[(1, 1)] = bad;
			check(&bad_a, &b, guess);
		}
		let block = mat![[T::from(1.0), T::from(2.0)], [T::from(2.0), nan]];
		check(&a, &block, guess);
	}
}

#[test]
fn bicgstab_rejects_nonfinite_inputs() {
	fn check<T: ComplexField<Real = f64>>(
		a: &Mat<T>,
		b: &Mat<T>,
		guess: InitialGuessStatus,
	) {
		let mut x = Mat::zeros(a.ncols(), b.ncols());
		let result = run_bicgstab(a, b, &mut x, guess, 1);
		assert!(
			matches!(result, Err(BicgError::NoConvergence { .. })),
			"{result:?}, {guess:?}"
		);
	}
	nonfinite_systems(f64::NAN, f64::INFINITY, check);
	nonfinite_systems(
		c64::new(0.0, f64::NAN),
		c64::new(0.0, f64::INFINITY),
		check,
	);
}

#[test]
fn lsmr_rejects_nonfinite_inputs() {
	fn check<T: ComplexField<Real = f64>>(
		a: &Mat<T>,
		b: &Mat<T>,
		guess: InitialGuessStatus,
	) {
		let mut x = Mat::zeros(a.ncols(), b.ncols());
		let result = run_lsmr(a, b, &mut x, guess, 1);
		assert!(
			matches!(result, Err(LsmrError::NoConvergence { .. })),
			"{result:?}, {guess:?}"
		);
	}
	nonfinite_systems(f64::NAN, f64::INFINITY, check);
	nonfinite_systems(
		c64::new(0.0, f64::NAN),
		c64::new(0.0, f64::INFINITY),
		check,
	);
}

#[test]
fn cg_reports_non_positive_definite_operator() {
	fn check<T: ComplexField<Real = f64>>(
		a: &Mat<T>,
		b: &Mat<T>,
		initial_guess: InitialGuessStatus,
	) {
		let id = IdentityPrecond { dim: a.ncols() };
		let req =
			conjugate_gradient_scratch(id, a.as_ref(), b.ncols(), Par::Seq);
		let mut x = Mat::zeros(a.ncols(), b.ncols());
		let result = conjugate_gradient(
			x.as_mut(),
			id,
			a.as_ref(),
			b.as_ref(),
			CgParams {
				initial_guess,
				..Default::default()
			},
			bounded_callback(1),
			Par::Seq,
			MemStack::new(&mut MemBuffer::new(req)),
		);
		assert!(
			matches!(result, Err(CgError::NonPositiveDefiniteOperator)),
			"{result:?}, {initial_guess:?}"
		);
	}
	nonfinite_systems(f64::NAN, f64::INFINITY, check);
	nonfinite_systems(
		c64::new(0.0, f64::NAN),
		c64::new(0.0, f64::INFINITY),
		check,
	);
}

#[test]
fn overflowing_norms_fail_on_finite_input() {
	let a = mat![[4.0, 1.0], [1.0, 3.0]];
	let b = mat![[1e308], [1e308]];
	for guess in GUESSES {
		let mut x = Mat::zeros(2, 1);
		let result = run_lsmr(&a, &b, &mut x, guess, 1);
		assert!(
			matches!(result, Err(LsmrError::NoConvergence { .. })),
			"{result:?}, {guess:?}"
		);
		let mut x = Mat::zeros(2, 1);
		let result = run_bicgstab(&a, &b, &mut x, guess, 1);
		assert!(
			matches!(result, Err(BicgError::NoConvergence { .. })),
			"{result:?}, {guess:?}"
		);
	}
}

#[test]
fn finite_system_converges_in_two_iterations() {
	let a = mat![[4.0, 1.0], [1.0, 3.0]];
	let b = mat![[6.0], [7.0]];
	let expected = mat![[1.0], [2.0]];
	for guess in GUESSES {
		let mut x = Mat::full(2, 1, 0.5);
		assert_eq!(
			run_bicgstab(&a, &b, &mut x, guess, 2).unwrap().iter_count,
			2
		);
		assert!((&x - &expected).norm_l2() < 1e-13);
		x.fill(0.5);
		assert_eq!(run_lsmr(&a, &b, &mut x, guess, 2).unwrap().iter_count, 2);
		assert!((&x - &expected).norm_l2() < 1e-13);
	}
}

#[test]
fn overflowing_reference_norm_rejects_an_exact_guess() {
	let a = Mat::identity(2, 2);
	let b = mat![[1.5e308], [1.5e308]];
	let guess = InitialGuessStatus::MaybeNonZero;
	// The initial residual is zero, but the reference norm is infinite.
	let result = run_bicgstab(&a, &b, &mut b.clone(), guess, 0);
	assert!(
		matches!(
			result,
			Err(BicgError::NoConvergence {
				abs_residual: 0.0,
				..
			})
		),
		"{result:?}"
	);
	let result = run_lsmr(&a, &b, &mut b.clone(), guess, 0);
	assert!(
		matches!(
			result,
			Err(LsmrError::NoConvergence {
				abs_residual: 0.0,
				..
			})
		),
		"{result:?}"
	);
}

#[test]
fn residual_becomes_nonfinite_during_first_iteration() {
	let mut x = Mat::zeros(2, 1);
	let guess = InitialGuessStatus::Zero;
	// BiCGSTAB's intermediate residual is [-1, 1], which A maps to zero.
	// The stabilizing step then divides by zero.
	let a = mat![[1.0, 1.0], [0.0, 0.0]];
	let b = mat![[1.0], [1.0]];
	let result = run_bicgstab(&a, &b, &mut x, guess, 1);
	assert!(
		matches!(result, Err(BicgError::NoConvergence { abs_residual, .. }) if !abs_residual.is_finite()),
		"{result:?}"
	);

	// A^T b is finite, but applying A to its normalized direction overflows.
	let a = mat![[1.0, 1.0], [f64::MAX, f64::MAX]];
	let b = mat![[1.0], [0.0]];
	let result = run_lsmr(&a, &b, &mut x, guess, 1);
	assert!(
		matches!(result, Err(LsmrError::NoConvergence { abs_residual, .. }) if !abs_residual.is_finite()),
		"{result:?}"
	);
}
