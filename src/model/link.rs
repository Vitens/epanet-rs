//! Generic `Link` type, `LinkTrait` and the `LinkType` variant for pipes, pumps and valves.

use crate::constants::Q_ZERO;
use crate::error::InputError;
use crate::model::options::{HeadlossFormula, SimulationOptions};
use crate::model::pipe::{Pipe, PipeLoss};
use crate::model::pump::Pump;
use crate::model::units::UnitConversion;
use crate::model::valve::{ThrottleLoss, Valve, ValveType};
use serde::{Deserialize, Serialize};

#[derive(Deserialize, Serialize, Clone)]
/// Link struct
pub struct Link {
    /// Link ID
    pub id: Box<str>,
    /// Link type (pipe, pump, valve)
    pub link_type: LinkType,
    /// Start node ID
    pub start_node_id: Box<str>,
    /// End node ID
    pub end_node_id: Box<str>,
    /// Initial status (open, closed, active)
    pub initial_status: LinkStatus,

    /// Optional vertices for the link (only relevant for graphical display)
    pub vertices: Option<Vec<(f64, f64)>>,

    /// Cached start and end node indices to avoid looking up the node map every time
    #[serde(skip)]
    pub start_node: usize,
    #[serde(skip)]
    pub end_node: usize,
}

#[derive(Deserialize, Serialize, Clone)]
pub enum LinkType {
    Pipe(Pipe),
    Pump(Pump),
    Valve(Valve),
}

/// Compact loss data for links whose coefficients only depend on flow,
/// resistance, setting and status. Rebuild when geometry or viscosity changes.
#[derive(Clone, Copy)]
pub(crate) enum PassiveLink {
    Pipe(PipeLoss),
    Throttle(ThrottleLoss),
}

impl PassiveLink {
    pub(crate) fn new(link: &Link, viscosity: f64) -> Option<Self> {
        match &link.link_type {
            LinkType::Pipe(pipe) => Some(Self::Pipe(PipeLoss::new(pipe, viscosity))),
            LinkType::Valve(valve) if valve.valve_type == ValveType::TCV => {
                Some(Self::Throttle(ThrottleLoss::new(valve)))
            }
            _ => None,
        }
    }

    #[inline]
    pub(crate) fn coefficients(
        &self,
        q: f64,
        resistance: f64,
        setting: f64,
        status: LinkStatus,
    ) -> (f64, f64) {
        match self {
            Self::Pipe(loss) => loss.coefficients(q, resistance, status),
            Self::Throttle(loss) => loss
                .fixed_coefficients(q, status)
                .unwrap_or_else(|| loss.active_coefficients(q, setting)),
        }
    }
}

// Source: EPANET 2.3 types.h
#[rustfmt::skip]
#[derive(PartialEq, Eq, Debug, Clone, Copy, Deserialize, Serialize, Default)]
pub enum LinkStatus {
    Xhead,       // pump cannot deliver head (closed)
    TempClosed,  // temporarily closed
    Closed,      // closed
    #[default]
    Open,        // Open
    Active,      // valve active (partially open)
    Xflow,       // pump exceeds maximum flow
    XFCV,        // FCV cannot supply flow
    XPressure,   // valve cannot supply pressure
    FixedOpen,   // fixed open
    FixedClosed, // fixed closed
}

impl std::fmt::Display for LinkStatus {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:?}", self)
    }
}

impl LinkStatus {
    pub fn is_closed(self) -> bool {
        matches!(
            self,
            Self::Closed | Self::FixedClosed | Self::TempClosed | Self::Xhead
        )
    }

    pub fn from_str(status: &str, is_valve: bool) -> Result<LinkStatus, InputError> {
        match status.to_uppercase().as_str() {
            "CLOSED" => {
                if is_valve {
                    Ok(LinkStatus::FixedClosed)
                } else {
                    Ok(LinkStatus::Closed)
                }
            }
            "OPEN" => {
                if is_valve {
                    Ok(LinkStatus::FixedOpen)
                } else {
                    Ok(LinkStatus::Open)
                }
            }
            "ACTIVE" => Ok(LinkStatus::Active),
            _ => Err(InputError::new(format!("Invalid link status '{}'", status))),
        }
    }
}
pub struct NodeModification {
    pub diagonal_add: f64,
    pub rhs_add: f64,
}

/// Inputs for computing a link's 1/G_ij and Y_ij coefficients (see [`LinkTrait::coefficients`]).
#[derive(Debug, Clone, Copy)]
pub struct CoefficientInputs {
    /// Current flow through the link (cfs)
    pub q: f64,
    /// Resistance of the link
    pub resistance: f64,
    /// Current setting of the link
    pub setting: f64,
    /// Current status of the link
    pub status: LinkStatus,
    /// Excess flow at the start node (used by PSV)
    pub excess_flow_upstream: f64,
    /// Excess flow at the end node (used by PRV)
    pub excess_flow_downstream: f64,
    /// Elevation of the start node (ft). Only PRV/PSV use the elevations, to translate
    /// their pressure-style setting into absolute head at the anchor node.
    pub elevation_upstream: f64,
    /// Elevation of the end node (ft)
    pub elevation_downstream: f64,
    /// Kinematic viscosity of the fluid (ft²/s), used by Darcy-Weisbach pipes
    pub viscosity: f64,
}

/// Inputs for updating a link's status after a flow update (see [`LinkTrait::update_status`]).
#[derive(Debug, Clone, Copy)]
pub struct StatusInputs {
    /// Current setting of the link
    pub setting: f64,
    /// Current status of the link
    pub status: LinkStatus,
    /// Updated flow through the link (cfs)
    pub flow: f64,
    /// Head at the start node (ft)
    pub head_upstream: f64,
    /// Head at the end node (ft)
    pub head_downstream: f64,
    /// Elevation of the start node (ft). Only PRV/PSV use the elevations.
    pub elevation_upstream: f64,
    /// Elevation of the end node (ft)
    pub elevation_downstream: f64,
}

pub struct LinkCoefficients {
    pub g_inv: f64,
    pub y: f64,
    /// New status of the link
    pub new_status: Option<LinkStatus>,
    /// Optional modification to upstream node (for PSV valves)
    pub upstream_modification: Option<NodeModification>,
    /// Optional modification to downstream node (for PSV valves)
    pub downstream_modification: Option<NodeModification>,
}

impl LinkCoefficients {
    /// Create a simple link coefficients struct with no matrix modifications (all links except PRV/PSV valves)
    #[inline]
    pub fn simple(g_inv: f64, y: f64) -> Self {
        Self {
            g_inv,
            y,
            new_status: None,
            upstream_modification: None,
            downstream_modification: None,
        }
    }
    #[inline]
    pub fn new_status(g_inv: f64, y: f64, new_status: LinkStatus) -> Self {
        Self {
            g_inv,
            y,
            new_status: Some(new_status),
            upstream_modification: None,
            downstream_modification: None,
        }
    }
}

pub trait LinkTrait {
    /// Calculate the 1/G_ij and Y_ij coefficients for the link.
    fn coefficients(&self, inputs: &CoefficientInputs) -> LinkCoefficients;
    /// Calculate the resistance of the link
    fn resistance(&self) -> f64;
    /// Update the status of the link.
    fn update_status(&self, inputs: &StatusInputs) -> Option<LinkStatus>;
    /// Get the initial flow of the link
    fn initial_flow(&self) -> f64;
}

impl LinkTrait for Link {
    #[inline]
    fn coefficients(&self, inputs: &CoefficientInputs) -> LinkCoefficients {
        match &self.link_type {
            LinkType::Pipe(pipe) => pipe.coefficients(inputs),
            LinkType::Pump(pump) => pump.coefficients(inputs),
            LinkType::Valve(valve) => valve.coefficients(inputs),
        }
    }
    #[inline]
    fn resistance(&self) -> f64 {
        match &self.link_type {
            LinkType::Pipe(pipe) => pipe.resistance(),
            LinkType::Pump(pump) => pump.resistance(),
            LinkType::Valve(valve) => valve.resistance(),
        }
    }
    #[inline]
    fn update_status(&self, inputs: &StatusInputs) -> Option<LinkStatus> {
        match &self.link_type {
            LinkType::Pipe(pipe) => pipe.update_status(inputs),
            LinkType::Pump(pump) => pump.update_status(inputs),
            LinkType::Valve(valve) => valve.update_status(inputs),
        }
    }
    fn initial_flow(&self) -> f64 {
        // if the link is fixed closed or closed, return 0 flow
        if self.initial_status == LinkStatus::FixedClosed
            || self.initial_status == LinkStatus::Closed
        {
            return Q_ZERO;
        }

        match &self.link_type {
            LinkType::Pipe(pipe) => pipe.initial_flow(),
            LinkType::Pump(pump) => pump.initial_flow(),
            LinkType::Valve(valve) => valve.initial_flow(),
        }
    }
}

impl UnitConversion for Link {
    fn convert_to_standard(&mut self, options: &SimulationOptions) {
        match &mut self.link_type {
            LinkType::Pipe(pipe) => pipe.convert_to_standard(options),
            LinkType::Pump(pump) => pump.convert_to_standard(options),
            LinkType::Valve(valve) => valve.convert_to_standard(options),
        }
    }
    fn convert_from_standard(&mut self, options: &SimulationOptions) {
        match &mut self.link_type {
            LinkType::Pipe(pipe) => pipe.convert_from_standard(options),
            LinkType::Pump(pump) => pump.convert_from_standard(options),
            LinkType::Valve(valve) => valve.convert_from_standard(options),
        }
    }
}

impl Link {
    /// Multiplier from an internal link setting to its rule threshold units.
    pub(crate) fn setting_factor(&self, options: &SimulationOptions) -> f64 {
        match &self.link_type {
            LinkType::Valve(v) => v.valve_type.setting_factor(options),
            _ => 1.0,
        }
    }

    /// Initial setting in solver units.
    pub fn initial_setting(&self) -> f64 {
        match &self.link_type {
            // EPANET exposes roughness as the pipe setting. Darcy–Weisbach
            // roughness is stored in millifeet here and in feet by EPANET.
            LinkType::Pipe(p) if p.headloss_formula == HeadlossFormula::DarcyWeisbach => {
                p.roughness / 1000.0
            }
            LinkType::Pipe(p) => p.roughness,
            LinkType::Pump(_) if self.initial_status.is_closed() => 0.0,
            LinkType::Pump(pump) => pump.speed,
            LinkType::Valve(valve) => valve.setting,
        }
    }
}
