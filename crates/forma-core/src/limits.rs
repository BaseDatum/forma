//! Single source of truth for primitive and curve tessellation segment limits.
//!
//! Both `forma-core` clamps and `forma-lang` clamp warnings reference these
//! constants so the kernel and language layers can never disagree.

use std::f64::consts::PI;

/// Maximum segment count for 1D-angular / single-sweep round primitives and curves
/// (`cyl`, `cone`, `revolve`, `pipe`, `loft`, `arc_tube`, `tube`, `bezier`, `nurbs`).
pub const SEGS_MAX_ROUND: usize = 4096;

/// Maximum primary segment count for 2D-grid primitives (`sphere` u-segs, `torus` major-segs, `thread` segs/turn).
pub const SEGS_MAX_SPHERE: usize = 2048;

/// Maximum secondary (meridional / minor) segment count for `sphere` v-segs and `torus` minor-segs.
pub const SEGS_MAX_SPHERE_SECONDARY: usize = SEGS_MAX_SPHERE / 2;

/// Maximum path points accepted by `tube`, `sweep`, and `deform("curve")`,
/// matching `SEGS_MAX_ROUND + 1` vertices produced by `arc_tube`, `bezier`, and `nurbs`.
pub const PATH_POINTS_MAX: usize = SEGS_MAX_ROUND + 1;

/// Inclusive `(min, max)` segment range for `cyl`.
pub const CYL_SEGS: (usize, usize) = (3, SEGS_MAX_ROUND);
/// Inclusive `(min, max)` segment range for `cone` / `frustum`.
pub const CONE_SEGS: (usize, usize) = (3, SEGS_MAX_ROUND);
/// Inclusive `(min, max)` circumferential (`u`) segment range for `sphere`.
pub const SPHERE_U_SEGS: (usize, usize) = (4, SEGS_MAX_SPHERE);
/// Inclusive `(min, max)` meridional (`v`) segment range for `sphere`.
pub const SPHERE_V_SEGS: (usize, usize) = (3, SEGS_MAX_SPHERE_SECONDARY);
/// Inclusive `(min, max)` major-ring segment range for `torus`.
pub const TORUS_MAJOR_SEGS: (usize, usize) = (6, SEGS_MAX_SPHERE);
/// Inclusive `(min, max)` minor-ring segment range for `torus`.
pub const TORUS_MINOR_SEGS: (usize, usize) = (4, SEGS_MAX_SPHERE_SECONDARY);
/// Inclusive `(min, max)` segment range for `revolve`.
pub const REVOLVE_SEGS: (usize, usize) = (6, SEGS_MAX_ROUND);
/// Inclusive `(min, max)` cross-section ring segment range for `tube`.
pub const TUBE_RING_SEGS: (usize, usize) = (6, SEGS_MAX_ROUND);
/// Inclusive `(min, max)` arc segment range for `arc_tube`.
pub const ARC_TUBE_SEGS: (usize, usize) = (4, SEGS_MAX_ROUND);
/// Inclusive `(min, max)` segment range for `pipe`.
pub const PIPE_SEGS: (usize, usize) = (6, SEGS_MAX_ROUND);
/// Inclusive `(min, max)` segment range for `loft`.
pub const LOFT_SEGS: (usize, usize) = (8, SEGS_MAX_ROUND);
/// Inclusive `(min, max)` segments-per-turn range for `thread`.
pub const THREAD_SEGS: (usize, usize) = (12, SEGS_MAX_SPHERE);
/// Inclusive `(min, max)` axial ring count range for `thread`.
pub const THREAD_RINGS: (usize, usize) = (8, SEGS_MAX_SPHERE);
/// Inclusive `(min, max)` segment range for `bezier`.
pub const BEZIER_SEGS: (usize, usize) = (4, SEGS_MAX_ROUND);
/// Inclusive `(min, max)` segment range for `nurbs` / `bspline`.
pub const NURBS_SEGS: (usize, usize) = (4, SEGS_MAX_ROUND);

/// Clamp `v` into an inclusive `(min, max)` range.
#[inline]
pub const fn clamp_range(v: usize, range: (usize, usize)) -> usize {
    if v < range.0 {
        range.0
    } else if v > range.1 {
        range.1
    } else {
        v
    }
}

/// Compute segment count `ceil(pi / acos(1 - tol / r))` for maximum chord deviation `tol`
/// on a circle of radius `radius`.
///
/// Uses the half-angle identity `acos(1 - x) == 2 * asin(sqrt(x / 2))` on `(0, 2)` to avoid
/// catastrophic cancellation when `tol << radius`. Returns `1` when `tol >= 2 * radius`
/// (caller clamps to the primitive's minimum).
pub fn segs_for_chord_tol(radius: f64, tol: f64) -> usize {
    if !radius.is_finite() || radius <= 0.0 || !tol.is_finite() || tol <= 0.0 {
        return 0;
    }
    let ratio = tol / radius;
    if ratio >= 2.0 {
        return 1;
    }
    let angle = 2.0 * (0.5 * ratio).sqrt().asin();
    if !angle.is_finite() || angle <= 0.0 {
        return usize::MAX;
    }
    let raw = (PI / angle).ceil();
    if !raw.is_finite() || raw >= usize::MAX as f64 {
        usize::MAX
    } else {
        raw as usize
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chord_tol_matches_exact_formula() {
        // r=1, tol=0.0001 -> pi / acos(0.9999) = 222.142... -> 223
        let n = segs_for_chord_tol(1.0, 0.0001);
        assert_eq!(n, 223);
        let sagitta_n = 1.0 - (PI / n as f64).cos();
        let sagitta_prev = 1.0 - (PI / (n - 1) as f64).cos();
        assert!(sagitta_n <= 0.0001);
        assert!(sagitta_prev > 0.0001);

        // Coarse tol >= 2*r stays finite (no NaN)
        assert_eq!(segs_for_chord_tol(1.0, 5.0), 1);

        // Ultra-tiny tol avoids 1.0 - ratio == 1.0 cancellation
        assert!(segs_for_chord_tol(1.0, 1e-18) > SEGS_MAX_ROUND);
    }
}
