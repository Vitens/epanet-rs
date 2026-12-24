//! EPANET rule-based controls. Rule thresholds and action settings stay in
//! input units. Convert hydraulic values at the boundary with the solver.
use crate::constants::TINY;
use crate::model::link::{LinkStatus, LinkType};
use crate::model::network::Network;
use crate::model::node::NodeType;
use crate::solver::state::SolverState;
use hashbrown::HashMap;
use serde::{Deserialize, Serialize};

const TOL: f64 = 0.001;
const DAY: usize = 86400;

#[derive(Debug, Deserialize, Serialize, Clone)]
pub struct Rule {
    /// Rule ID
    pub id: Box<str>,
    // List of conditions
    pub conditions: Vec<RuleCondition>,
    // Actions
    pub actions: Vec<RuleAction>,
    /// Higher values have precedence. Equal priorities retain file order.
    pub priority: Option<f64>,
    #[serde(default)]
    pub disabled: bool,
}

/// Node condition attributes
#[derive(
    Debug, Deserialize, Serialize, Clone, PartialEq, Eq, strum::EnumString, strum::Display,
)]
#[strum(serialize_all = "UPPERCASE", ascii_case_insensitive)]
pub enum NodeAttribute {
    Demand,
    #[strum(serialize = "GRADE", to_string = "HEAD")]
    Head,
    Pressure,
}
/// Tank condition attributes
#[derive(
    Debug, Deserialize, Serialize, Clone, PartialEq, Eq, strum::EnumString, strum::Display,
)]
#[strum(serialize_all = "UPPERCASE", ascii_case_insensitive)]
pub enum TankAttribute {
    Level,
    FillTime,
    DrainTime,
}
/// Link condition attributes
#[derive(
    Debug, Deserialize, Serialize, Clone, PartialEq, Eq, strum::EnumString, strum::Display,
)]
#[strum(serialize_all = "UPPERCASE", ascii_case_insensitive)]
pub enum LinkAttribute {
    Flow,
    Status,
    Setting,
}
/// System condition attributes
#[derive(
    Debug, Deserialize, Serialize, Clone, PartialEq, Eq, strum::EnumString, strum::Display,
)]
#[strum(serialize_all = "UPPERCASE", ascii_case_insensitive)]
pub enum SystemAttribute {
    Demand,
    Time,
    ClockTime,
}

/// Rule condition target
#[derive(Debug, Deserialize, Serialize, Clone, PartialEq, Eq)]
pub enum RuleConditionTarget {
    Node {
        id: Box<str>,
        attribute: NodeAttribute,
    },
    Tank {
        id: Box<str>,
        attribute: TankAttribute,
    },
    Link {
        id: Box<str>,
        attribute: LinkAttribute,
    },
    System {
        attribute: SystemAttribute,
    },
}
/// Rule condition value
#[derive(Debug, Deserialize, Serialize, Clone, PartialEq)]
pub enum ConditionValue {
    Number(f64),
    Status(LinkStatus),
    Time(usize),
}

#[derive(Debug, Deserialize, Serialize, Clone, PartialEq, Eq)]
pub enum RuleConditionOperator {
    Or,
    And,
}

#[derive(
    strum::EnumString, strum::Display, Debug, Deserialize, Serialize, Clone, PartialEq, Eq,
)]
pub enum ComparisonOperator {
    #[strum(serialize = "IS", serialize = "=")]
    Eq,
    #[strum(serialize = "NOT", serialize = "<>")]
    Ne,
    #[strum(serialize = "ABOVE", serialize = ">")]
    Gt,
    #[strum(serialize = "BELOW", serialize = "<")]
    Lt,
    #[strum(serialize = ">=")]
    Ge,
    #[strum(serialize = "<=")]
    Le,
}

impl ComparisonOperator {
    /// Compare two floating point values with a small tolerance to absorb numerical noise.
    fn compare_f64(&self, lhs: f64, rhs: f64) -> bool {
        // Match EPANET 2.3.5 checkvalue, including its asymmetric
        // tolerance for strict and inclusive numeric comparisons.
        match self {
            Self::Eq => (lhs - rhs).abs() <= TOL,
            Self::Ne => (lhs - rhs).abs() >= TOL,
            Self::Gt => lhs >= rhs - TOL,
            Self::Lt => lhs <= rhs + TOL,
            Self::Ge => lhs >= rhs + TOL,
            Self::Le => lhs <= rhs - TOL,
        }
    }

    fn compare_time(&self, now: usize, target: usize, interval: usize, clock: bool) -> bool {
        match self {
            Self::Eq | Self::Ne => {
                // Equality means that the target occurred in (previous, now].
                let reached = if clock {
                    target < DAY && (now + DAY - target) % DAY < interval
                } else {
                    target <= now && now - target < interval
                };
                reached == matches!(self, Self::Eq)
            }
            Self::Gt => now > target,
            Self::Ge => now >= target,
            Self::Lt => now < target,
            Self::Le => now <= target,
        }
    }

    /// Compare two link statuses; only equality / inequality are meaningful.
    fn compare_status(&self, lhs: LinkStatus, rhs: LinkStatus) -> bool {
        match self {
            ComparisonOperator::Eq => lhs == rhs,
            ComparisonOperator::Ne => lhs != rhs,
            _ => false,
        }
    }
}

/// Condition
#[derive(Debug, Deserialize, Serialize, Clone)]
pub struct RuleCondition {
    pub operator: RuleConditionOperator,
    pub target: RuleConditionTarget,
    pub comparison: ComparisonOperator,
    pub value: ConditionValue,
}

impl RuleCondition {
    /// Evaluate whether the condition currently holds against the given solver state.
    /// `time` is the elapsed simulation time in seconds and `clocktime` is the time of day in seconds.
    pub fn is_active(
        &self,
        state: &SolverState,
        network: &Network,
        time: usize,
        clocktime: usize,
    ) -> bool {
        self.evaluate(state, network, time, clocktime, 1)
    }

    fn evaluate(
        &self,
        state: &SolverState,
        network: &Network,
        time: usize,
        clock: usize,
        interval: usize,
    ) -> bool {
        let options = &network.options;
        let flow = options.flow_units.per_cfs();
        let length = options.unit_system.per_feet();
        let value = match &self.target {
            RuleConditionTarget::System {
                attribute: SystemAttribute::Demand,
            } => state.system_demand * flow,
            RuleConditionTarget::System { attribute } => {
                let target = match self.value {
                    ConditionValue::Time(t) => t,
                    // Older serialized rules stored seconds as a number.
                    ConditionValue::Number(t) => t as usize,
                    _ => return false,
                };
                let is_clock = *attribute == SystemAttribute::ClockTime;
                let now = if is_clock { clock % DAY } else { time };
                return self
                    .comparison
                    .compare_time(now, target, interval, is_clock);
            }
            RuleConditionTarget::Node { id, attribute } => {
                let Some(&i) = network.node_map.get(id) else {
                    return false;
                };
                match attribute {
                    NodeAttribute::Demand => state.demands[i] * flow,
                    NodeAttribute::Head => state.heads[i] * length,
                    NodeAttribute::Pressure => {
                        (state.heads[i] - network.nodes[i].elevation) * options.pressure_factor()
                    }
                }
            }
            RuleConditionTarget::Tank { id, attribute } => {
                let Some(&i) = network.node_map.get(id) else {
                    return false;
                };
                let NodeType::Tank(tank) = &network.nodes[i].node_type else {
                    return false;
                };
                let level = state.heads[i] - tank.elevation;
                let q = state.demands[i];
                match attribute {
                    TankAttribute::Level => level * length,
                    TankAttribute::FillTime | TankAttribute::DrainTime => {
                        let volume = match attribute {
                            TankAttribute::FillTime if q > TINY => tank.max_volume(),
                            TankAttribute::DrainTime if q < -TINY => tank.min_volume(),
                            _ => return false,
                        };
                        let ConditionValue::Number(hours) = self.value else {
                            return false;
                        };
                        return self.comparison.compare_f64(
                            (volume - tank.volume_at_level(level)) / q,
                            hours * 3600.,
                        );
                    }
                }
            }
            RuleConditionTarget::Link { id, attribute } => {
                let Some(&i) = network.link_map.get(id) else {
                    return false;
                };
                let status = state.statuses[i];
                match attribute {
                    LinkAttribute::Flow => state.flows[i].abs() * flow,
                    LinkAttribute::Setting => {
                        if matches!(status, LinkStatus::FixedOpen | LinkStatus::FixedClosed) {
                            return false;
                        }
                        state.settings[i] * network.links[i].setting_factor(options)
                    }
                    LinkAttribute::Status => {
                        let ConditionValue::Status(target) = self.value else {
                            return false;
                        };
                        let actual = if status.is_closed() {
                            LinkStatus::Closed
                        } else if status == LinkStatus::Active {
                            status
                        } else {
                            LinkStatus::Open
                        };
                        return self.comparison.compare_status(actual, target);
                    }
                }
            }
        };
        matches!(self.value, ConditionValue::Number(target) if self.comparison.compare_f64(value, target))
    }
}

/// Action struct
#[derive(Debug, Deserialize, Serialize, Clone)]
pub struct RuleAction {
    /// Id of the link targeted by action
    pub link_id: Box<str>,
    /// Setting to apply (if set)
    pub setting: Option<f64>,
    /// Status to apply (if set)
    pub status: Option<LinkStatus>,
    /// True for actions in the ELSE branch.
    pub default_active: bool,
}

impl RuleAction {
    /// Apply a winning action. Only a real change requests a hydraulic solve.
    fn apply(&self, i: usize, network: &Network, state: &mut SolverState) -> bool {
        let link = &network.links[i];
        let old = state.statuses[i];
        let mut status;
        let mut setting = state.settings[i];
        if let Some(value) = self.setting {
            let new = value / link.setting_factor(&network.options);
            if (new - setting).abs() <= TOL
                && !matches!(old, LinkStatus::FixedOpen | LinkStatus::FixedClosed)
            {
                return false;
            }
            setting = new;
            status = match link.link_type {
                LinkType::Pump(_) if setting == 0.0 => LinkStatus::Closed,
                LinkType::Pump(_) => LinkStatus::Open,
                LinkType::Valve(_) => LinkStatus::Active,
                LinkType::Pipe(_) => return false,
            };
        } else if let Some(target) = self.status {
            match target {
                LinkStatus::Open if old.is_closed() => {
                    status = LinkStatus::Open;
                    match link.link_type {
                        LinkType::Pump(_) => setting = 1.0,
                        LinkType::Valve(_) => status = LinkStatus::FixedOpen,
                        _ => {}
                    }
                }
                LinkStatus::Closed if !old.is_closed() => {
                    status = LinkStatus::Closed;
                    match link.link_type {
                        LinkType::Pump(_) => setting = 0.0,
                        LinkType::Valve(_) => status = LinkStatus::FixedClosed,
                        _ => {}
                    }
                }
                LinkStatus::Active
                    if matches!(old, LinkStatus::FixedClosed | LinkStatus::FixedOpen) =>
                {
                    status = LinkStatus::Active;
                }
                _ => return false,
            }
        } else {
            return false;
        }
        if old.is_closed()
            && !status.is_closed()
            && let LinkType::Pump(pump) = &link.link_type
        {
            state.flows[i] = pump
                .head_curve
                .as_ref()
                .map_or(1., |curve| curve.statistics.q_initial * setting);
        }
        state.statuses[i] = status;
        state.settings[i] = setting;
        true
    }
}

impl Rule {
    fn matches(&self, network: &Network, state: &SolverState, time: usize, dt: usize) -> bool {
        let clock = (time + network.options.time_options.start_clocktime) % DAY;
        // EPANET groups adjacent OR clauses before combining groups with AND.
        self.conditions
            .chunk_by(|_, next| next.operator == RuleConditionOperator::Or)
            .all(|group| {
                group
                    .iter()
                    .any(|c| c.evaluate(state, network, time, clock, dt))
            })
    }

    pub(crate) fn references_link(&self, link: &str) -> bool {
        self.actions.iter().any(|a| a.link_id.as_ref() == link)
            || self.conditions.iter().any(
                |c| matches!(&c.target, RuleConditionTarget::Link {id, ..} if id.as_ref() == link),
            )
    }

    pub(crate) fn references_node(&self, node: &str) -> bool {
        self.conditions.iter().any(|c| matches!(&c.target,
            RuleConditionTarget::Node {id, ..} | RuleConditionTarget::Tank {id, ..} if id.as_ref() == node))
    }
}

/// Advance tanks and evaluate all enabled rules on the same hydraulic state.
/// Stop at the first change, even between scheduled hydraulic/report steps.
pub(crate) fn advance_with_rules(
    network: &Network,
    state: &mut SolverState,
    start: usize,
    limit: usize,
    has_tanks: bool,
) -> usize {
    let step = network.options.time_options.rule_step();
    let mut elapsed = 0;
    let mut winners: HashMap<usize, (f64, &RuleAction)> = HashMap::new();
    while elapsed < limit {
        let dt = (step - (start + elapsed) % step).min(limit - elapsed);
        elapsed += dt;
        if has_tanks {
            state.update_tanks(network, dt);
        }
        for rule in network.rules.iter().filter(|r| !r.disabled) {
            let active = rule.matches(network, state, start + elapsed, dt);
            let priority = rule.priority.unwrap_or(0.0);
            for action in rule.actions.iter().filter(|a| a.default_active != active) {
                let Some(&index) = network.link_map.get(&action.link_id) else {
                    continue;
                };
                // First action in file order wins ties, including no-op actions.
                let winner = winners.entry(index).or_insert((priority, action));
                if priority > winner.0 {
                    *winner = (priority, action);
                }
            }
        }
        let mut changed = false;
        for (index, (_, action)) in winners.drain() {
            changed |= action.apply(index, network, state);
        }
        if changed {
            break;
        }
    }
    elapsed
}
