//! `SimulationOptions`: headloss formula, demand model, time options, tolerances and units.

use crate::constants::{MperFT, VISCOSITY};
use crate::model::units::{FlowUnits, PressureUnits, UnitSystem};
use serde::{Deserialize, Serialize};

#[derive(Debug, Eq, PartialEq, Clone, Copy, Deserialize, Serialize, strum::Display)]
pub enum HeadlossFormula {
    HazenWilliams, // H-W
    DarcyWeisbach, // D-W
    ChezyManning,  // C-M
}

#[derive(Debug, Eq, PartialEq, Clone, Copy, Deserialize, Serialize, strum::Display)]
pub enum DemandModel {
    // Pressure Driven Analysis
    PDA,
    // Demand Driven Analysis (default)
    DDA,
}

#[derive(Debug, Deserialize, Serialize, Clone)]
pub struct TimeOptions {
    pub duration: usize,           // duration of the simulation in seconds
    pub hydraulic_timestep: usize, // hydraulic timestep in seconds
    pub report_timestep: usize,    // report timestep in seconds
    pub pattern_timestep: usize,   // pattern timestep in seconds
    pub pattern_start: usize,      // pattern start in seconds
    pub start_clocktime: usize,    // start clocktime in seconds
    /// Rule evaluation interval in seconds. Zero selects one tenth of the hydraulic step.
    #[serde(default)]
    pub rule_timestep: usize,
}

impl TimeOptions {
    pub fn rule_step(&self) -> usize {
        let hydraulic = self
            .hydraulic_timestep
            .min(self.report_timestep)
            .min(self.pattern_timestep);
        match self.rule_timestep {
            0 => hydraulic / 10,
            step => step.min(hydraulic),
        }
        .max(1)
    }
}

impl Default for TimeOptions {
    fn default() -> Self {
        Self {
            duration: 0,
            hydraulic_timestep: 3600,
            report_timestep: 3600,
            pattern_timestep: 3600,
            pattern_start: 0,
            start_clocktime: 0,
            rule_timestep: 0,
        }
    }
}

#[derive(Debug, Deserialize, Serialize, Clone)]
pub struct SimulationOptions {
    //
    pub flow_units: FlowUnits,
    pub pressure_units: PressureUnits,
    pub unit_system: UnitSystem,
    pub headloss_formula: HeadlossFormula,

    pub demand_multiplier: f64,

    pub max_trials: usize,
    pub accuracy: f64,
    pub max_flow_change: Option<f64>,
    pub check_frequency: usize,
    pub max_check: usize,

    pub specific_gravity: f64,
    pub viscosity: f64,

    pub emitter_exponent: f64,

    pub pattern: Option<Box<str>>,

    pub time_options: TimeOptions,

    pub demand_model: DemandModel,

    pub minimum_pressure: f64,
    pub required_pressure: f64,
    pub pressure_exponent: f64,

    // damping limit
    pub damping_limit: f64,
}

/// Default implementation for SimulationOptions
impl Default for SimulationOptions {
    fn default() -> Self {
        Self {
            flow_units: FlowUnits::CFS,
            pressure_units: PressureUnits::PSI,
            unit_system: UnitSystem::US,
            headloss_formula: HeadlossFormula::HazenWilliams,
            demand_multiplier: 1.0,
            max_trials: 40,
            accuracy: 0.001,
            max_flow_change: None,
            check_frequency: 2,
            emitter_exponent: 2.0,
            specific_gravity: 1.0,
            viscosity: 1.0,
            max_check: 10,
            pattern: None,
            time_options: TimeOptions::default(),
            demand_model: DemandModel::DDA,
            minimum_pressure: 0.0,
            required_pressure: 10.0,
            pressure_exponent: 0.5,
            damping_limit: 0.00,
        }
    }
}
// create a new simulation options with the given flow units and headloss formula
impl SimulationOptions {
    pub fn new(flow_units: FlowUnits, headloss_formula: HeadlossFormula) -> Self {
        let mut options = Self::default();
        // set the unit system based on the flow units
        options.flow_units = flow_units;
        options.unit_system = match flow_units {
            FlowUnits::CFS | FlowUnits::GPM | FlowUnits::MGD | FlowUnits::IMGD | FlowUnits::AFD => {
                UnitSystem::US
            }
            FlowUnits::LPS
            | FlowUnits::LPM
            | FlowUnits::MLD
            | FlowUnits::CMS
            | FlowUnits::CMH
            | FlowUnits::CMD => UnitSystem::SI,
        };
        // set the default pressure units based on the unit system
        options.pressure_units = match options.unit_system {
            UnitSystem::US => PressureUnits::PSI,
            UnitSystem::SI => PressureUnits::METERS,
        };

        options.headloss_formula = headloss_formula;

        // convert the options to standard units
        options.convert_to_standard();

        options
    }
}

// unit conversion methods for simulationoptions
impl SimulationOptions {
    /// User pressure units per foot of hydraulic head.
    pub(crate) fn pressure_factor(&self) -> f64 {
        let factor = self.pressure_units.per_feet();
        match self.pressure_units {
            PressureUnits::METERS | PressureUnits::FEET => factor,
            _ => factor * self.specific_gravity,
        }
    }

    /// Kinematic viscosity in ft²/s, derived from the `Viscosity` option like EPANET 2.3:
    /// a value above 1e-3 is a multiplier on the viscosity of water at 20 °C, otherwise it is
    /// an absolute kinematic viscosity in user units (ft²/s for US, m²/s for SI).
    pub fn kinematic_viscosity(&self) -> f64 {
        if self.viscosity > 1e-3 {
            self.viscosity * VISCOSITY
        } else {
            let ucf = match self.unit_system {
                UnitSystem::US => 1.0,
                UnitSystem::SI => MperFT * MperFT,
            };
            self.viscosity / ucf
        }
    }

    pub fn convert_to_standard(&mut self) {
        self.minimum_pressure /= self.pressure_units.per_feet();
        self.required_pressure /= self.pressure_units.per_feet();
    }
    pub fn convert_from_standard(&mut self) {
        self.minimum_pressure *= self.pressure_units.per_feet();
        self.required_pressure *= self.pressure_units.per_feet();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kinematic_viscosity_default_is_water_at_20c() {
        let options = SimulationOptions::default();
        assert_eq!(options.kinematic_viscosity(), VISCOSITY);
    }

    #[test]
    fn kinematic_viscosity_multiplier() {
        let options = SimulationOptions {
            viscosity: 1.32,
            ..SimulationOptions::default()
        };
        assert!((options.kinematic_viscosity() - 1.32 * VISCOSITY).abs() < 1e-15);
    }

    #[test]
    fn kinematic_viscosity_absolute_si() {
        let options = SimulationOptions {
            viscosity: 1.3e-6, // m²/s
            unit_system: UnitSystem::SI,
            ..SimulationOptions::default()
        };
        assert!((options.kinematic_viscosity() - 1.3e-6 / (MperFT * MperFT)).abs() < 1e-15);
    }

    #[test]
    fn kinematic_viscosity_absolute_us() {
        let options = SimulationOptions {
            viscosity: 1.4e-5, // ft²/s
            unit_system: UnitSystem::US,
            ..SimulationOptions::default()
        };
        assert_eq!(options.kinematic_viscosity(), 1.4e-5);
    }
}
