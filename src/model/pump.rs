//! `Pump` link: head-flow behaviour derived from a head curve or a fixed design point.

use crate::constants::*;
use crate::model::curve::HeadCurve;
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

impl Pump {
    /// Whether a pump is treated as a closed link (closed, stalled or zero speed)
    #[inline]
    fn is_closed(status: LinkStatus, setting: f64) -> bool {
        status == LinkStatus::Closed
            || status == LinkStatus::Xhead
            || status == LinkStatus::TempClosed
            || setting == 0.0
    }

    /// Whether the reverse-flow barrier determines the pump head loss at flow `q`
    #[inline]
    pub fn barrier_active(&self, q: f64, status: LinkStatus, setting: f64) -> bool {
        q < 0.0 && !Pump::is_closed(status, setting)
    }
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
        if Pump::is_closed(status, setting) {
            return LinkCoefficients::simple(1.0 / BIG_VALUE, q);
        }

        // Prevent negative flow using a barrier function (similar to check_valve). The barrier is
        // added on top of the zero-flow head loss of the pump curve, so that head loss is
        // continuous at q = 0 and reverse flow only occurs once the head exceeds the shutoff head
        if q < 0.0 {
            let shutoff_hloss = match &self.head_curve {
                Some(curve) => curve.shutoff_head_loss(setting),
                None => 0.0,
            };
            let a = BIG_VALUE * q;
            let b = (a * a + CV_HEAD_EPSILON).sqrt();
            let hloss = shutoff_hloss + (a - b) * 0.5;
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

#[cfg(test)]
mod barrier_tests {
    use super::*;

    fn pump() -> Pump {
        Pump {
            speed: 1.0,
            head_curve_id: None,
            power: 0.0,
            head_curve: None,
        }
    }

    #[test]
    fn barrier_active_only_for_reversed_flow_of_running_pump() {
        assert!(pump().barrier_active(-1.0, LinkStatus::Open, 1.0));
        assert!(!pump().barrier_active(0.0, LinkStatus::Open, 1.0));
        assert!(!pump().barrier_active(1.0, LinkStatus::Open, 1.0));
    }

    #[test]
    fn barrier_inactive_for_closed_pumps() {
        for status in [
            LinkStatus::Closed,
            LinkStatus::Xhead,
            LinkStatus::TempClosed,
        ] {
            assert!(!pump().barrier_active(-1.0, status, 1.0));
        }
        // zero speed acts as a closed pump
        assert!(!pump().barrier_active(-1.0, LinkStatus::Open, 0.0));
    }
}
