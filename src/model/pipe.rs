//! `Pipe` link: resistance, headloss and coefficients for Darcy-Weisbach, Hazen-Williams and Chezy-Manning.

use crate::constants::*;
use crate::model::link::LinkStatus;
use crate::model::link::{CoefficientInputs, LinkCoefficients, LinkTrait, StatusInputs};
use crate::model::options::{HeadlossFormula, SimulationOptions};
use crate::model::units::{Cfs, Ft, UnitConversion, UnitSystem};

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
    pub roughness: f64, // roughness is either in millifeet (Darcy-Weisbach) or unitless (Hazen-Williams, Chezy-Manning)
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
    minor_loss: f64,
    scaled_roughness: f64,
    viscosity_diameter: f64,
}

impl PipeLoss {
    #[inline]
    pub(crate) fn new(pipe: &Pipe, viscosity: f64) -> Self {
        Self {
            headloss_formula: pipe.headloss_formula,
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
        if status.is_closed() {
            return (1.0 / BIG_VALUE, q);
        }

        if self.headloss_formula == HeadlossFormula::DarcyWeisbach {
            self.dw_coefficients(q, r)
        } else {
            self.hw_coefficients(q, r)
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

    /// Calculate the coefficients for the Darcy Weisbach headloss formula
    #[inline]
    fn dw_coefficients(&self, q: f64, r: f64) -> (f64, f64) {
        let q_abs = q.abs();
        let s = self.viscosity_diameter;
        if q_abs <= A2 * s {
            self.laminar(q, r)
        } else {
            self.nonlinear::<true>(q, r, q_abs / s >= A1)
        }
    }

    /// Hagen-Poiseuille formula for laminar flow (Re <= 2000).
    #[inline]
    fn laminar(&self, q: f64, r: f64) -> (f64, f64) {
        let q_abs = q.abs();
        let s = self.viscosity_diameter;
        let ml = self.minor_loss;
        let r = 16.0 * PI * s * r;
        let hloss = q * ml.mul_add(q_abs, r);
        let hgrad = (2.0 * ml).mul_add(q_abs, r);

        (1.0 / hgrad, hloss / hgrad)
    }

    #[inline(always)]
    fn nonlinear<const PRECISE: bool>(&self, q: f64, r: f64, turbulent: bool) -> (f64, f64) {
        let q_abs = q.abs();
        let ml = self.minor_loss;
        let (f, dfdq) =
            self.dw_friction_factor::<PRECISE>(q_abs, self.viscosity_diameter, turbulent);
        let r1 = f.mul_add(r, ml);
        let hloss = r1 * q_abs * q;
        let hgrad = (2.0 * r1).mul_add(q_abs, dfdq * r * q_abs * q_abs);

        (1.0 / hgrad, hloss / hgrad)
    }

    #[inline(always)]
    // Calculate the Darcy Weisbach friction factor and its derivative
    fn dw_friction_factor<const PRECISE: bool>(
        &self,
        q: f64,
        s: f64,
        turbulent: bool,
    ) -> (f64, f64) {
        let w = q / s;
        // Re >= 4000, use Swamee & Jain approximation

        if turbulent {
            let y1 = A8
                / if PRECISE {
                    w.powf(0.9)
                } else {
                    fastapprox::fast::pow(w as f32, 0.9) as f64
                };
            let y2 = self.scaled_roughness + y1;
            let y3 = A9
                * if PRECISE {
                    y2.ln()
                } else {
                    fastapprox::fast::ln(y2 as f32) as f64
                };
            let f = 1.0 / y3.powi(2);
            let dfdq = 1.8 * f * y1 * A9 / y2 / y3 / q;

            (f, dfdq)

        // Use interpolating polynomials by E. Dunlop for transition flow (2000 < Re < 4000)
        } else {
            let y2 = self.scaled_roughness + AB;
            let y3 = A9
                * if PRECISE {
                    y2.ln()
                } else {
                    fastapprox::fast::ln(y2 as f32) as f64
                };
            let fa = 1.0 / (y3 * y3);
            let fb = (2.0 + AC / (y2 * y3)) * fa;
            let r = w / A2;
            let x1 = fa.mul_add(7.0, -fb);
            let x2 = fb.mul_add(2.5, fa.mul_add(-17.0, 0.128));
            let x3 = fa.mul_add(13.0, -0.128) - (fb + fb);
            let x4 = fb.mul_add(0.5, fa.mul_add(-3.0, 0.032));
            let f = r.mul_add(r.mul_add(r.mul_add(x4, x3), x2), x1);
            let dfdq = r.mul_add(x3.mul_add(2.0, r * 3.0 * x4), x2) / s / A2;

            (f, dfdq)
        }
    }

    pub(crate) fn supports_batch(&self) -> bool {
        self.headloss_formula == HeadlossFormula::DarcyWeisbach
    }

    /// Reorder only the independent coefficient evaluations. The Jacobian
    /// entries are scattered in the original network order after this pass.
    pub(crate) fn batch<const N: usize, const PRECISE: bool>(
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
                let closed = statuses[i].is_closed();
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
            Self::nonlinear_batch::<false, PRECISE>(
                &ids[1][..lengths[1]],
                &entry,
                resistances,
                &mut store,
            );
            Self::nonlinear_batch::<true, PRECISE>(
                &ids[2][..lengths[2]],
                &entry,
                resistances,
                &mut store,
            );
            for &id in &ids[3][..lengths[3]] {
                let (i, lane, _, q) = entry(id);
                store(i, lane, (1.0 / BIG_VALUE, q));
            }
        }
    }

    #[inline]
    fn nonlinear_batch<const TURBULENT: bool, const PRECISE: bool>(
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
                coeff[k] = pipe.nonlinear::<PRECISE>(q, r[k], TURBULENT);
            }
            for k in 0..WIDTH {
                store(inputs[k].0, inputs[k].1, coeff[k]);
            }
        }
        for &id in chunks.remainder() {
            let (i, lane, pipe, q) = entry(id);
            store(
                i,
                lane,
                pipe.nonlinear::<PRECISE>(q, resistances[i], TURBULENT),
            );
        }
    }
}

impl UnitConversion for Pipe {
    fn convert_to_standard(&mut self, options: &SimulationOptions) {
        if options.unit_system == UnitSystem::US {
            self.diameter /= 12.0; // convert in to ft
        } else {
            self.diameter /= 1000.0 * MperFT; // mm to ft
        }

        // convert length from the given unit system to feet
        self.length /= options.unit_system.per_feet();

        // Match EPANET’s conversion to feet before storing millifeet.
        if self.headloss_formula == HeadlossFormula::DarcyWeisbach
            && options.unit_system != UnitSystem::US
        {
            self.roughness = self.roughness / (1000.0 * options.unit_system.per_feet()) * 1000.0;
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

    fn check_batch<const N: usize, const PRECISE: bool>() {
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
                let (g, y) = if !PRECISE && !statuses[i].is_closed() && q.abs() > A2 * s {
                    pipe.nonlinear::<false>(*q, resistances[i], q.abs() / s >= A1)
                } else {
                    pipe.coefficients(*q, resistances[i], statuses[i])
                };
                expected[i][lane] = Some((g.to_bits(), y.to_bits()));
            }
            pipes.push((i, pipe));
        }
        let mut actual = [[None; N]; LINKS];
        PipeLoss::batch::<N, PRECISE>(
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
        check_batch::<1, true>();
        check_batch::<2, true>();
        check_batch::<1, false>();
        check_batch::<2, false>();
    }
}
