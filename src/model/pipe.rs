//! `Pipe` link: resistance, headloss and coefficients for Darcy-Weisbach, Hazen-Williams and Chezy-Manning.

use crate::constants::*;
use crate::model::link::LinkStatus;
use crate::model::link::{CoefficientInputs, LinkCoefficients, LinkTrait, StatusInputs};
use crate::model::options::{HeadlossFormula, SimulationOptions};
use crate::model::units::{Cfs, Ft, UnitConversion, UnitSystem};

use fastapprox;
use serde::{Deserialize, Serialize};

// Constants used for computing Darcy-Weisbach friction factor (src: hydcoefs.c from EPANET 2.3)
const A1: f64 = 3.141_592_653_589_793_4e3; // 1000*PI
const A2: f64 = 1.570_796_326_794_896_7e3; // 500*PI
const A8: f64 = 4.618_413_198_590_667; // 5.74*(PI/4)^.9
const A9: f64 = -8.685_889_638_065_036e-1; // -2/ln(10)
const AB: f64 = 3.288_954_763_453_990_7e-3; // 5.74/(4000^.9)
const AC: f64 = -5.142_149_657_990_939e-3; // AA*AB

#[derive(Debug, Deserialize, Serialize, Clone)]
pub struct Pipe {
    pub diameter: Ft,
    pub length: Ft,
    pub roughness: f64, // roughness is either in ft (Darcy-Weisbach) or unitless (Hazen-Williams, Chezy-Manning)
    pub minor_loss: f64,
    pub check_valve: bool,
    /// Headloss formula to use for the pipe
    pub headloss_formula: HeadlossFormula,
}

const H_EXPONENT: f64 = 1.852; // Hazen-Williams exponent

impl LinkTrait for Pipe {
    #[inline]
    fn coefficients(&self, inputs: &CoefficientInputs) -> LinkCoefficients {
        let (g_inv, y) = PipeLoss::new(self, inputs.viscosity).coefficients(
            inputs.q,
            inputs.resistance,
            inputs.status,
        );
        LinkCoefficients::simple(g_inv, y)
    }

    fn resistance(&self) -> f64 {
        match self.headloss_formula {
            HeadlossFormula::HazenWilliams => {
                4.727 * self.roughness.powf(-1.852) * self.diameter.powf(-4.871) * self.length
            }
            HeadlossFormula::DarcyWeisbach => {
                // D-W f factor is included in the resistance calculation
                self.length
                    / 2.0
                    / 32.2
                    / self.diameter
                    / (PI * self.diameter.powi(2) / 4.0).powi(2)
            }
            HeadlossFormula::ChezyManning => {
                panic!("Chezy Manning headloss formula not yet implemented");
            }
        }
    }

    fn update_status(&self, inputs: &StatusInputs) -> Option<LinkStatus> {
        if inputs.status == LinkStatus::TempClosed {
            return Some(LinkStatus::Open); // reopen the pipe if it was temporarily closed
        }
        None
    }

    fn initial_flow(&self) -> f64 {
        // return the initial flow of the pipe corresponding to 1 ft/s velocity
        0.25 * std::f64::consts::PI * self.diameter.powi(2)
    }
}

/// Flow-independent parameters for the hydraulic iteration. In particular,
/// the Darcy-Weisbach roughness term is shared by transitional and turbulent flows.
#[derive(Clone, Copy)]
pub(crate) struct PipeLoss {
    headloss_formula: HeadlossFormula,
    check_valve: bool,
    minor_loss: f64,
    scaled_roughness: f64,
    viscosity_diameter: f64,
}

impl PipeLoss {
    #[inline]
    pub(crate) fn new(pipe: &Pipe, viscosity: f64) -> Self {
        Self {
            headloss_formula: pipe.headloss_formula,
            check_valve: pipe.check_valve,
            minor_loss: pipe.minor_loss,
            scaled_roughness: if pipe.headloss_formula == HeadlossFormula::DarcyWeisbach {
                (pipe.roughness / 1000.0) / pipe.diameter / 3.7
            } else {
                0.0
            },
            viscosity_diameter: viscosity * pipe.diameter,
        }
    }

    #[inline]
    pub(crate) fn coefficients(&self, q: Cfs, r: f64, status: LinkStatus) -> (f64, f64) {
        // for closed pipes use headloss formula hloss = BIG_VALUE * q
        if status == LinkStatus::Closed || status == LinkStatus::TempClosed {
            return (1.0 / BIG_VALUE, q);
        }

        let (g_inv, y) = if self.headloss_formula == HeadlossFormula::DarcyWeisbach {
            self.dw_coefficients(q, r)
        } else {
            self.hw_coefficients(q, r)
        };

        if self.check_valve {
            Self::add_cv_head_loss(q, g_inv, y)
        } else {
            (g_inv, y)
        }
    }

    /// Calculate the coefficients for the Hazen-Williams headloss formula.
    #[inline]
    fn hw_coefficients(&self, q: Cfs, r: f64) -> (f64, f64) {
        // take the absolute value of the flow
        let q_abs = q.abs();
        // minor loss coefficient
        let ml = self.minor_loss;
        // hydraulic exponent factor
        let n = H_EXPONENT;

        // Friction head loss gradient
        let mut hgrad = n * r * q_abs.powf(n - 1.0);
        // use linear function for very small gradient
        let mut hloss = if hgrad < RQ_TOL {
            hgrad = RQ_TOL;
            hgrad * q_abs
        } else {
            hgrad * q_abs / n
        };

        // contribution of minor losses
        if ml > 0.0 {
            hloss += ml * q_abs.powi(2);
            hgrad += 2.0 * ml * q_abs;
        }
        // adjust the headloss to the sign of the flow
        hloss *= q.signum();

        (1.0 / hgrad, hloss / hgrad)
    }

    /// Continuous check-valve barrier added on top of normal pipe head loss preventing reverse flow, replaces valve checks in EPANET2.3
    #[inline]
    fn add_cv_head_loss(q: Cfs, g_inv: f64, y: f64) -> (f64, f64) {
        let hgrad = 1.0 / g_inv;
        let hloss = y * hgrad;
        // add a small offset to the flow to prevent head errors for zero flow networks
        let a = BIG_VALUE * (q + Q_ZERO);
        let b = (a * a + CV_HEAD_EPSILON).sqrt();
        let hloss = hloss + (a - b) * 0.5;
        let hgrad = hgrad + BIG_VALUE * (1.0 - a / b) * 0.5;
        (1.0 / hgrad, hloss / hgrad)
    }

    /// Calculate the coefficients for the Darcy Weisbach headloss formula
    #[inline]
    fn dw_coefficients(&self, q: f64, r: f64) -> (f64, f64) {
        let q_abs = q.abs();
        let s = self.viscosity_diameter;
        if q_abs <= A2 * s {
            self.laminar(q, r)
        } else {
            self.nonlinear(q, r, q_abs / s >= A1)
        }
    }

    /// Hagen-Poiseuille formula for laminar flow (Re <= 2000).
    #[inline]
    fn laminar(&self, q: f64, r: f64) -> (f64, f64) {
        let q_abs = q.abs();
        let s = self.viscosity_diameter;
        let ml = self.minor_loss;
        let r = 16.0 * PI * s * r;
        let hloss = q * (r + ml * q_abs);
        let hgrad = r + 2.0 * ml * q_abs;

        (1.0 / hgrad, hloss / hgrad)
    }

    #[inline(always)]
    fn nonlinear(&self, q: f64, r: f64, turbulent: bool) -> (f64, f64) {
        let q_abs = q.abs();
        let ml = self.minor_loss;
        let (f, dfdq) = self.dw_friction_factor(q_abs, self.viscosity_diameter, turbulent);
        let r1 = f * r + ml;
        let hloss = r1 * q_abs * q;
        let hgrad = (2.0 * r1 * q_abs) + (dfdq * r * q_abs.powi(2));

        (1.0 / hgrad, hloss / hgrad)
    }

    #[inline(always)]
    // Calculate the Darcy Weisbach friction factor and its derivative
    fn dw_friction_factor(&self, q: f64, s: f64, turbulent: bool) -> (f64, f64) {
        let w = q / s;
        // Re >= 4000, use Swamee & Jain approximation

        if turbulent {
            // let y1 = A8 / w.powf(0.9);
            let y1 = A8 / fastapprox::fast::pow(w as f32, 0.9) as f64;
            let y2 = self.scaled_roughness + y1;
            // let y3 = A9 * y2.ln();
            let y3 = A9 * fastapprox::fast::ln(y2 as f32) as f64;
            let f = 1.0 / y3.powi(2);
            let dfdq = 1.8 * f * y1 * A9 / y2 / y3 / q;

            (f, dfdq)

        // Use interpolating polynomials by E. Dunlop for transition flow (2000 < Re < 4000)
        } else {
            Self::transitional(q, s, self.transition_coefficients())
        }
    }

    #[inline]
    fn transition_coefficients(&self) -> [f64; 4] {
        let y2 = self.scaled_roughness + AB;
        let y3 = A9 * fastapprox::fast::ln(y2 as f32) as f64;
        let fa = 1.0 / (y3 * y3);
        let fb = (2.0 + AC / (y2 * y3)) * fa;
        let x1 = 7.0 * fa - fb;
        let x2 = 0.128 - 17.0 * fa + 2.5 * fb;
        let x3 = -0.128 + 13.0 * fa - (fb + fb);
        let x4 = 0.032 - 3.0 * fa + 0.5 * fb;
        [x1, x2, x3, x4]
    }

    #[inline(always)]
    fn transitional(q: f64, s: f64, [x1, x2, x3, x4]: [f64; 4]) -> (f64, f64) {
        let r = (q / s) / A2;
        let f = x1 + r * (x2 + r * (x3 + r * x4));
        let dfdq = (x2 + r * (2.0 * x3 + r * 3.0 * x4)) / s / A2;

        (f, dfdq)
    }

    pub(crate) fn supports_batch(&self) -> bool {
        self.headloss_formula == HeadlossFormula::DarcyWeisbach && !self.check_valve
    }

    /// Reorder only the independent coefficient evaluations. The Jacobian
    /// entries are scattered in the original network order after this pass.
    pub(crate) fn batch<const N: usize>(
        pipes: &[(usize, Self)],
        resistances: &[f64],
        statuses: &[LinkStatus],
        flow: impl Fn(usize, usize) -> f64,
        mut store: impl FnMut(usize, usize, (f64, f64)),
    ) {
        if pipes.is_empty() {
            return;
        }
        // Each queue entry identifies a pipe and a report within the block.
        // Limiting blocks to 256 evaluations keeps all four queues in 1 KiB.
        const BLOCK: usize = u8::MAX as usize + 1;
        let mut ids = [[0u8; BLOCK]; 4];
        for block in pipes.chunks(BLOCK / N) {
            let mut lengths = [0; 4];
            for (j, &(i, pipe)) in block.iter().enumerate() {
                let s = pipe.viscosity_diameter;
                let closed = matches!(statuses[i], LinkStatus::Closed | LinkStatus::TempClosed);
                for lane in 0..N {
                    let q = flow(i, lane).abs();
                    let laminar = q <= A2 * s;
                    let turbulent = q / s >= A1;
                    // 0 laminar, 1 transitional, 2 turbulent, 3 closed.
                    let group = usize::from(!laminar) * (1 + usize::from(turbulent));
                    let group = if closed { 3 } else { group };
                    ids[group][lengths[group]] = (j * N + lane) as u8;
                    lengths[group] += 1;
                }
            }
            let entry = |id: u8| {
                let (i, pipe) = block[id as usize / N];
                let lane = id as usize % N;
                (i, lane, pipe, flow(i, lane))
            };
            for &id in &ids[0][..lengths[0]] {
                let (i, lane, pipe, q) = entry(id);
                store(i, lane, pipe.laminar(q, resistances[i]));
            }
            Self::nonlinear_batch::<false>(&ids[1][..lengths[1]], &entry, resistances, &mut store);
            Self::nonlinear_batch::<true>(&ids[2][..lengths[2]], &entry, resistances, &mut store);
            for &id in &ids[3][..lengths[3]] {
                let (i, lane, _, q) = entry(id);
                store(i, lane, (1.0 / BIG_VALUE, q));
            }
        }
    }

    #[inline]
    fn nonlinear_batch<const TURBULENT: bool>(
        ids: &[u8],
        entry: impl Fn(u8) -> (usize, usize, Self, f64),
        resistances: &[f64],
        mut store: impl FnMut(usize, usize, (f64, f64)),
    ) {
        // Keep gathers and scatters outside the arithmetic loop. With a
        // common Reynolds regime LLVM can vectorize all four evaluations.
        const WIDTH: usize = 4;
        let mut chunks = ids.chunks_exact(WIDTH);
        for chunk in &mut chunks {
            let inputs: [_; WIDTH] = std::array::from_fn(|k| entry(chunk[k]));
            let r = inputs.map(|(i, _, _, _)| resistances[i]);
            let mut coeff = [(0.0, 0.0); WIDTH];
            for k in 0..WIDTH {
                let (_, _, pipe, q) = inputs[k];
                coeff[k] = pipe.nonlinear(q, r[k], TURBULENT);
            }
            for k in 0..WIDTH {
                store(inputs[k].0, inputs[k].1, coeff[k]);
            }
        }
        for &id in chunks.remainder() {
            let (i, lane, pipe, q) = entry(id);
            store(i, lane, pipe.nonlinear(q, resistances[i], TURBULENT));
        }
    }
}

/// Constant Darcy-Weisbach parameters for open, unchecked pipes in a
/// passive network. The indices refer to the order used by the reduction.
#[derive(Default)]
pub(crate) struct FixedPipes {
    pipes: Vec<OpenPipe>,
    transition: Vec<[f64; 4]>,
    scalar: Vec<(usize, PipeLoss, f64)>,
}

struct OpenPipe {
    index: usize,
    scale: f64,
    roughness: f64,
    resistance: f64,
    linear: f64,
    laminar_max: f64,
    turbulent_min: f64,
}

impl OpenPipe {
    #[inline(always)]
    fn turbulent(&self, flow: f64) -> (f64, f64) {
        let a = flow.abs();
        // With f = 1/y², the turbulent gradient is R |Q| f (2 + |Q| f'/f).
        // Cancel the flow in f' before the division. The friction factor
        // uses the same power and logarithm as dw_friction_factor.
        let t = A8 / fastapprox::fast::pow((a / self.scale) as f32, 0.9) as f64;
        let z = self.roughness + t;
        let y = A9 * fastapprox::fast::ln(z as f32) as f64;
        let slope = self.resistance * a / (y * y);
        let grad = slope * (2.0 + 1.8 * A9 * t / (z * y));
        (grad, flow * (grad - slope))
    }
}

impl FixedPipes {
    pub(crate) fn new(items: impl Iterator<Item = (usize, PipeLoss, f64)>) -> Self {
        let mut pipes = Vec::with_capacity(items.size_hint().0);
        let mut transition = Vec::with_capacity(items.size_hint().0);
        let mut scalar = Vec::new();
        for (index, pipe, resistance) in items {
            debug_assert!(pipe.supports_batch());
            let scale = pipe.viscosity_diameter;
            let threshold = A1 * scale;
            if pipe.minor_loss != 0.0 || !(threshold.is_finite() && threshold > 0.0) {
                scalar.push((index, pipe, resistance));
                continue;
            }
            // Find the first positive flow that satisfies q / scale >= A1.
            // Rounding the product A1 * scale can put that cutoff one
            // representable value to either side. Check it once per pipe.
            let previous = f64::from_bits(threshold.to_bits() - 1);
            let turbulent_min = if threshold / scale < A1 {
                f64::from_bits(threshold.to_bits() + 1)
            } else if previous / scale >= A1 {
                previous
            } else {
                threshold
            };
            let linear = 16.0 * PI * scale * resistance;
            pipes.push(OpenPipe {
                index,
                scale,
                roughness: pipe.scaled_roughness,
                resistance,
                linear,
                laminar_max: A2 * scale,
                turbulent_min,
            });
            transition.push(pipe.transition_coefficients());
        }
        Self {
            pipes,
            transition,
            scalar,
        }
    }

    /// Linearized drop = gradient * Q_new - offset. Paths sum these
    /// terms directly, so no reciprocal is needed per open pipe.
    pub(crate) fn linearize(&self, flow: &[f64], gradient: &mut [f64], offset: &mut [f64]) {
        const BLOCK: usize = u8::MAX as usize + 1;
        let mut transition = [0u8; BLOCK];
        let mut turbulent = [0u8; BLOCK];
        for (block, coefficients) in self.pipes.chunks(BLOCK).zip(self.transition.chunks(BLOCK)) {
            let (mut n_transition, mut n_turbulent) = (0, 0);
            for (j, p) in block.iter().enumerate() {
                let q = flow[p.index];
                // For laminar flow the linearized law goes through the origin.
                // Only the two nonlinear regimes need to overwrite it.
                gradient[p.index] = p.linear;
                offset[p.index] = 0.;
                let laminar = q.abs() <= p.laminar_max;
                let high = q.abs() >= p.turbulent_min;
                // Both writes go to free slots. Advance only the queue
                // whose result needs to replace the laminar estimate.
                transition[n_transition] = j as u8;
                turbulent[n_turbulent] = j as u8;
                n_transition += usize::from(!laminar & !high);
                n_turbulent += usize::from(high);
            }
            for &id in &transition[..n_transition] {
                let p = &block[id as usize];
                let q = flow[p.index];
                let a = q.abs();
                let [x1, x2, x3, x4] = coefficients[id as usize];
                let r = a / p.laminar_max;
                let f = x1 + r * (x2 + r * (x3 + r * x4));
                // d = |Q| df/d|Q| = r df/dr for the transition polynomial.
                let d = r * (x2 + r * (2. * x3 + r * 3. * x4));
                let r1 = f * p.resistance;
                let grad = p.resistance * a * (2. * f + d);
                gradient[p.index] = grad;
                offset[p.index] = q * (grad - r1 * a);
            }
            const WIDTH: usize = 4;
            let mut chunks = turbulent[..n_turbulent].chunks_exact(WIDTH);
            for chunk in &mut chunks {
                let input: [_; WIDTH] = std::array::from_fn(|j| {
                    let p = &block[chunk[j] as usize];
                    (p, flow[p.index])
                });
                let mut out = [(0.0, 0.0); WIDTH];
                for j in 0..WIDTH {
                    out[j] = input[j].0.turbulent(input[j].1);
                }
                for j in 0..WIDTH {
                    let i = input[j].0.index;
                    (gradient[i], offset[i]) = out[j];
                }
            }
            for &id in chunks.remainder() {
                let p = &block[id as usize];
                (gradient[p.index], offset[p.index]) = p.turbulent(flow[p.index]);
            }
        }
        for &(i, p, r) in &self.scalar {
            let (inv, off) = p.dw_coefficients(flow[i], r);
            gradient[i] = inv.recip();
            offset[i] = (flow[i] - off) * gradient[i];
        }
    }
}

impl UnitConversion for Pipe {
    fn convert_to_standard(&mut self, options: &SimulationOptions) {
        if options.unit_system == UnitSystem::US {
            self.diameter /= 12.0; // convert in to ft
        } else {
            self.diameter /= 1000.0; // convert mm to m
        }

        // convert diameter from the given unit system to feet
        self.diameter /= options.unit_system.per_feet();

        // convert length from the given unit system to feet
        self.length /= options.unit_system.per_feet();

        // if the headloss formula is Darcy Weisbach, convert roughness from the given unit system to feet
        if self.headloss_formula == HeadlossFormula::DarcyWeisbach {
            self.roughness /= options.unit_system.per_feet();
        }
    }

    fn convert_from_standard(&mut self, options: &SimulationOptions) {
        if options.unit_system == UnitSystem::US {
            self.diameter *= 12.0; // convert ft to in
        } else {
            self.diameter *= options.unit_system.per_feet() * 1000.0; // convert ft to mm
        }

        // convert length from feet to the given unit system
        self.length *= options.unit_system.per_feet();

        // if the headloss formula is Darcy Weisbach, convert roughness from feet to the given unit system
        if self.headloss_formula == HeadlossFormula::DarcyWeisbach {
            self.roughness *= options.unit_system.per_feet();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check_batch<const N: usize>() {
        // Sparse link ids, more than one 256-entry block, and scalar tails.
        // Shift the flow regime across reports for the same pipe.
        const LINKS: usize = 601;
        let ratios = [0.0, -0.0, A2, -A2, 2300.0, -2468.0, A1, -5800.0, 8000.0];
        let mut pipes = Vec::new();
        let mut flows = [[0.0; N]; LINKS];
        let mut resistances = [0.0; LINKS];
        let mut statuses = [LinkStatus::Open; LINKS];
        let mut expected = [[None; N]; LINKS];
        for i in (0..LINKS).step_by(2) {
            let s = 1e-5 + i as f64 * 1e-9;
            let pipe = PipeLoss {
                headloss_formula: HeadlossFormula::DarcyWeisbach,
                check_valve: false,
                minor_loss: (i % 7) as f64 * 0.02,
                scaled_roughness: i as f64 * 1e-6,
                viscosity_diameter: s,
            };
            resistances[i] = 100.0 + i as f64;
            statuses[i] = match i % 23 {
                1 => LinkStatus::Closed,
                2 => LinkStatus::TempClosed,
                _ => LinkStatus::Open,
            };
            for (lane, q) in flows[i].iter_mut().enumerate() {
                *q = s * ratios[(i + 4 * lane) % ratios.len()];
                let (g, y) = pipe.coefficients(*q, resistances[i], statuses[i]);
                expected[i][lane] = Some((g.to_bits(), y.to_bits()));
            }
            pipes.push((i, pipe));
        }
        let mut actual = [[None; N]; LINKS];
        PipeLoss::batch::<N>(
            &pipes,
            &resistances,
            &statuses,
            |i, lane| flows[i][lane],
            |i, lane, (g, y)| {
                assert!(actual[i][lane].is_none());
                actual[i][lane] = Some((g.to_bits(), y.to_bits()));
            },
        );
        for i in 0..LINKS {
            assert_eq!(actual[i], expected[i], "link {i}, {N} reports");
        }
    }

    #[test]
    fn batched_dw_matches_scalar_for_mixed_regimes_and_tail() {
        check_batch::<1>();
        check_batch::<2>();
    }

    #[test]
    fn prepared_open_pipes_match_scalar_with_sparse_indices() {
        let n = 1351;
        let mut flows = vec![0.0; n];
        let mut items = Vec::new();
        let mut expected = vec![(0.0f64, 0.0f64); n];
        let mut g = vec![0.0; n];
        let mut y = vec![0.0; n];
        for i in (0..n).step_by(2) {
            let s = 1e-5 + i as f64 * 1e-8;
            let p = PipeLoss {
                headloss_formula: HeadlossFormula::DarcyWeisbach,
                check_valve: false,
                minor_loss: if i % 17 == 0 { 0.15 } else { 0.0 },
                scaled_roughness: i as f64 * 1e-6,
                viscosity_diameter: s,
            };
            let r = 100.0 + i as f64;
            items.push((i, p, r));
        }
        let prepared = FixedPipes::new(items.iter().copied());
        let ratios = [0.0, -0.0, A2, -A2, 2100.0, -2320.0, A1, -4123.0, 12654.0];
        for offset in 0..ratios.len() + 2 {
            for &(i, p, r) in &items {
                let threshold = p.viscosity_diameter * A1;
                flows[i] = match offset {
                    0 => f64::from_bits(threshold.to_bits() - 1),
                    1 => f64::from_bits(threshold.to_bits() + 1),
                    _ => p.viscosity_diameter * ratios[(i + offset) % ratios.len()],
                };
                expected[i] = p.coefficients(flows[i], r, LinkStatus::Open);
            }
            prepared.linearize(&flows, &mut g, &mut y);
            for i in 0..n {
                let (inv, correction) = expected[i];
                if i % 2 != 0 {
                    assert_eq!((g[i], y[i]), (0., 0.));
                    continue;
                }
                // Compare both the tangent and its value at the operating
                // point, accounting for the inverse representation of the
                // scalar law and the order of floating-point calculations.
                let loss = flows[i] * g[i] - y[i];
                let expected_loss = correction / inv;
                assert!((g[i] * inv - 1.).abs() < 1e-13, "gradient for link {i}");
                assert!(
                    (loss - expected_loss).abs() <= 1e-13 * expected_loss.abs(),
                    "head loss for link {i}"
                );
            }
        }
    }
}
