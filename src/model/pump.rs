//! `Pump` link: head-flow behaviour derived from a head curve or a fixed design point.

use crate::constants::*;
use crate::model::curve::{HeadCurve, HeadCurveType};
use crate::model::link::{
    CoefficientInputs, LinkCoefficients, LinkStatus, LinkTrait, StatusInputs,
};
use crate::model::network::Network;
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
    pub(crate) fn network_coefficients(
        &self,
        inputs: &CoefficientInputs,
        network: &Network,
    ) -> LinkCoefficients {
        // EPANET selects the segment in the original curve units. Selecting
        // it in cfs can pick the other slope at a tabulated breakpoint.
        if !inputs.status.is_closed()
            && inputs.setting > 0.0
            && let Some(h) = &self.head_curve
            && h.curve_type == HeadCurveType::Custom
            && let Some(id) = &self.head_curve_id
            && let Some(&curve) = network.curve_map.get(id)
        {
            let flow = network.options.flow_units.per_cfs();
            let head = network.options.unit_system.per_feet();
            let (intercept, slope) =
                network.curves[curve].coefficients(inputs.q.abs() / inputs.setting * flow);
            let grad = -slope * flow / head * inputs.setting;
            let loss = grad.mul_add(inputs.q, -intercept / head * inputs.setting.powi(2));
            return LinkCoefficients::simple(1.0 / grad, loss / grad);
        }
        self.coefficients(inputs)
    }
}

impl LinkTrait for Pump {
    #[inline]
    fn coefficients(&self, inputs: &CoefficientInputs) -> LinkCoefficients {
        let CoefficientInputs {
            q, setting, status, ..
        } = *inputs;
        // for closed pumps, stalled pumps, or pumps with zero speed, act as closed pipe
        if status.is_closed() || setting == 0.0 {
            return LinkCoefficients::simple(1.0 / BIG_VALUE, q);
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

        let (hgrad, hloss) = curve.curve_coefficients(q, setting);

        LinkCoefficients::simple(1.0 / hgrad, hloss / hgrad)
    }
    fn resistance(&self) -> f64 {
        BIG_VALUE
    }

    fn update_status(&self, inputs: &StatusInputs) -> Option<LinkStatus> {
        if inputs.status == LinkStatus::Xhead {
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
mod tests {
    use super::*;
    use crate::model::curve::Curve;
    use crate::model::options::HeadlossFormula;
    use crate::model::units::FlowUnits;

    #[test]
    fn custom_curve_uses_the_original_units_at_a_breakpoint() {
        let mut network = Network::new(FlowUnits::CMH, HeadlossFormula::DarcyWeisbach);
        let curve = Curve {
            id: "lift".into(),
            x: vec![0.0, 13.0, 26.0, 39.0],
            y: vec![50.0, 47.0, 34.0, 10.0],
        };
        let head_curve = HeadCurve::new(
            &curve,
            &network.options.flow_units,
            &network.options.unit_system,
        )
        .unwrap();
        let pump = Pump {
            speed: 1.0,
            power: 0.0,
            head_curve_id: Some(curve.id.clone()),
            head_curve: Some(head_curve),
        };
        network.curve_map.insert(curve.id.clone(), 0);
        network.curves.push(curve);

        // Converting the trial flow back to m³/h rounds it just above
        // 13. EPANET selects the second segment, with slope -1.
        let inputs = CoefficientInputs {
            q: 13.0 / CMHperCFS,
            setting: 1.0,
            status: LinkStatus::Open,
            resistance: 0.0,
            excess_flow_upstream: 0.0,
            excess_flow_downstream: 0.0,
            elevation_upstream: 0.0,
            elevation_downstream: 0.0,
            viscosity: 0.0,
        };
        let result = pump.network_coefficients(&inputs, &network);
        assert!((result.g_inv - MperFT / CMHperCFS).abs() < 1e-14);
        assert!((result.y / result.g_inv + 47.0 / MperFT).abs() < 1e-12);
    }
}
