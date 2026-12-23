//! `Pump` link: head-flow behaviour derived from a head curve or a fixed design point.

use crate::constants::*;
use crate::model::curve::{HeadCurve, HeadCurveType};
use crate::model::link::{LinkCoefficients, LinkStatus, LinkTrait};
use crate::model::options::SimulationOptions;
use crate::model::units::UnitConversion;
use serde::{Deserialize, Serialize};

#[derive(Debug, Deserialize, Serialize, Clone)]
pub struct Pump {
    pub speed: f64,
    pub head_curve_id: Option<Box<str>>,
    pub power: f64,

    // Pump curve for custom curves
    #[serde(skip)]
    pub head_curve: Option<HeadCurve>,
}

impl LinkTrait for Pump {
    #[inline]
    fn coefficients(
        &self,
        q: f64,
        _resistance: f64,
        setting: f64,
        status: LinkStatus,
        _: f64,
        _: f64,
        _: f64,
        _: f64,
    ) -> LinkCoefficients {
        // for closed pumps, stalled pumps, or pumps with speed, act as closed pipe
        if status == LinkStatus::Closed
            || status == LinkStatus::Xhead
            || status == LinkStatus::TempClosed
            || setting == 0.0
        {
            return LinkCoefficients::simple(1.0 / BIG_VALUE, q);
        }

        // A reverse trial flow must still include the pump's shutoff head.
        // Otherwise an open pump lifting water can get stuck at near-zero flow.
        if q < 0.0 {
            let shutoff = self.head_curve.as_ref().map_or(0.0, |curve| {
                let head = match curve.curve_type {
                    // A custom curve's first point can be at a nonzero flow.
                    HeadCurveType::Custom => curve.coefficients(0.0).0,
                    _ => curve.statistics.h_shutoff,
                };
                head * setting.powi(2)
            });
            let a = BIG_VALUE * q;
            let b = (a * a + CV_HEAD_EPSILON).sqrt();
            let hloss = (a - b) * 0.5 - shutoff;
            let hgrad = BIG_VALUE * (1.0 - a / b) * 0.5;
            return LinkCoefficients::simple(1.0 / hgrad, hloss / hgrad);
        }
        // if no pump curve, treat pump as open valve
        if self.head_curve.is_none() && self.power == 0.0 {
            return LinkCoefficients::simple(1.0 / SMALL_VALUE, q);
        }

        // if no pump curve, and power is non-zero, treat as constant power (HP) pump
        if self.head_curve.is_none() && self.power > 0.0 {
            let r = -8.814 * self.power;
            let hgrad = -r / q.powi(2);
            if hgrad > BIG_VALUE {
                let hloss = -hgrad * q;
                return LinkCoefficients::simple(1.0 / BIG_VALUE, hloss / hgrad);
            } else if hgrad < RQ_TOL {
                let hloss = -hgrad * q;
                return LinkCoefficients::simple(1.0 / RQ_TOL, hloss / hgrad);
            } else {
                let hloss = r / q;
                return LinkCoefficients::simple(1.0 / hgrad, hloss / hgrad);
            }
        }

        // get the curve coefficients (save to unwrap now)
        let curve = self.head_curve.as_ref().unwrap();

        let q_abs = q.abs();
        // get the curve coefficients
        let (hgrad, hloss) = curve.curve_coefficients(q_abs, setting);

        LinkCoefficients::simple(1.0 / hgrad, hloss / hgrad)
    }
    fn resistance(&self) -> f64 {
        BIG_VALUE
    }

    fn update_status(
        &self,
        _: f64,
        status: LinkStatus,
        _: f64,
        _: f64,
        _: f64,
        _: f64,
        _: f64,
    ) -> Option<LinkStatus> {
        if status == LinkStatus::Xhead {
            return Some(LinkStatus::Open); // reopen the pipe if it was temporarily closed
        }
        None
    }

    fn initial_flow(&self) -> f64 {
        if self.speed == 0.0 {
            return Q_ZERO;
        }
        if let Some(head_curve) = &self.head_curve {
            head_curve.statistics.q_initial * self.speed
        } else {
            1.0 // constant power pump
        }
    }
}

impl UnitConversion for Pump {
    fn convert_to_standard(&mut self, options: &SimulationOptions) {
        // convert the power from the given unit system to horsepower
        self.power /= options.unit_system.per_horsepower();
    }

    fn convert_from_standard(&mut self, options: &SimulationOptions) {
        // convert the power from horsepower to the given unit system
        self.power *= options.unit_system.per_horsepower();
    }
}
