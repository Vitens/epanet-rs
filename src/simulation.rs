//! High-level extended-period simulation driver for sequential and parallel hydraulic solves.

/*!
The simulation driver is responsible for managing the simulation workflow for sequential and parallel solving of hydraulic networks and collecting results at each report step.

The simulation driver updates the network state with the changes to the network, applies patterns and controls, updates tank levels and advances the time step until the simulation is complete.

Example:
```rust no_run
use epanet_rs::simulation::Simulation;
use epanet_rs::model::network::modify::PipeUpdate;

# fn main() -> Result<(), Box<dyn std::error::Error>> {
// load the network from a file
let mut simulation = Simulation::from_file("tests/pump.inp")?;
// run a complete simulation
simulation.solve_hydraulics(false)?;
// modify the network
simulation.network.update_pipe("P1", &PipeUpdate {
  roughness: Some(0.2),
  ..Default::default()
})?;
// run the simulation again
simulation.solve_hydraulics(false)?;
# Ok(())
# }
```
 */

use rayon::prelude::*;

use simplelog::{debug, warn};

use crate::error::{InputError, SolverError};
use crate::model::network::Network;
use crate::model::node::NodeType;
use crate::model::options::{DemandModel, HeadlossFormula, SimulationOptions};
use crate::model::units::FlowUnits;
use crate::solver::hydraulicsolver::HydraulicSolver;
use crate::solver::plan::SolvePlan;
use crate::solver::result::SolverResult;
use crate::solver::state::{PatternPlan, SolverState};

use crate::model::control::ControlCondition;

pub struct Simulation {
    pub network: Network,
    pub solver: Option<HydraulicSolver>,
    pub state: Option<SolverState>,
    pub time: usize,
    pub skip_timesteps: bool,
    /// flag to indicate if the simulation is solved
    pub solved: bool,
}

impl Simulation {
    /// Creates a new simulation from an input file.
    pub fn from_file(path: &str) -> Result<Self, InputError> {
        let network = Network::from_file(path)?;
        Ok(Self::new(network))
    }
    /// Creates a new simulation with the given network and options.
    pub fn init(flow_units: FlowUnits, headloss_formula: HeadlossFormula) -> Self {
        let network = Network {
            options: SimulationOptions::new(flow_units, headloss_formula),
            ..Network::default()
        };

        Self::new(network)
    }

    /// Creates a new simulation, allocating the hydraulic solver and initializing state.
    /// Functionally equivalent to EN_openH followed by EN_initH.
    pub fn new(network: Network) -> Self {
        Self {
            network,
            solver: None,
            state: None,
            time: 0,
            skip_timesteps: true,
            solved: false,
        }
    }

    /// Resets the simulation to initial conditions (time = 0, fresh state).
    /// Equivalent to EN_initH.
    pub fn initialize_hydraulics(&mut self) -> Result<(), SolverError> {
        // update the solver if the network version has changed
        self.solver = Some(HydraulicSolver::new(&self.network)?);
        self.state = Some(SolverState::new_with_initial_values(&self.network));
        self.network.reset_changes();
        self.time = 0;
        self.solved = false;
        Ok(())
    }

    /// Applies patterns and controls, then solves hydraulics at the given time.
    /// Returns the solved state at the given time.
    /// Equivalent to EN_runH.
    pub fn run_hydraulics(&mut self) -> Result<usize, SolverError> {
        // check if the solver is initialized and that its topology matches the network
        let needs_reinit = match self.solver.as_ref() {
            Some(solver) => self.network.topology_version != solver.topology_version,
            None => return Err(SolverError::NotInitialized),
        };
        if needs_reinit {
            self.initialize_hydraulics()?;
        }

        let solver = self.solver.as_ref().unwrap();
        let state = self.state.as_mut().unwrap();

        // update the state with the changes to the network
        state.update_with_network_changes(&mut self.network);

        state.apply_patterns(&self.network, self.time);
        state.apply_controls(&self.network, self.time);
        self.state = Some(solver.solve(&self.network, state)?);
        // set the solved flag to true
        self.solved = true;
        Ok(self.time)
    }

    /// Advances to the next hydraulic time step (updating tank levels).
    /// Returns the time step length in seconds. Returns 0 when the simulation is complete or the state is not initialized.
    /// Equivalent to EN_nextH.
    pub fn next_hydraulic_timestep(&mut self) -> usize {
        // unwrap the state, if it is none, return 0
        let Some(state) = self.state.as_mut() else {
            return 0;
        };

        Self::advance_time(
            &self.network,
            state,
            &mut self.time,
            self.skip_timesteps,
            self.network.has_tanks(),
        )
    }

    fn advance_time(
        network: &Network,
        state: &mut SolverState,
        time: &mut usize,
        skip_timesteps: bool,
        has_tanks: bool,
    ) -> usize {
        let duration = network.options.time_options.duration;
        if *time >= duration {
            return 0;
        }
        let timestep = Self::calculate_time_step(network, state, *time, skip_timesteps, has_tanks)
            .min(duration - *time);
        if has_tanks {
            state.update_tanks(network, timestep);
        }
        *time += timestep;
        timestep
    }

    /// Runs a complete hydraulic simulation, collecting results at each report step.
    /// Equivalent to EN_solveH.
    /// Simulations can be run in parallel or sequentially. Parallel mode is only supported for networks without tanks or pressure controls.
    /// Returns a SolverResult containing the flows and heads at each report step.
    pub fn solve_hydraulics(&mut self, parallel: bool) -> Result<SolverResult, SolverError> {
        self.solve_series(parallel, 1)
    }

    /// Advance in time order, using up to `workers` CPU threads inside each
    /// hydraulic iteration. Every step starts from the previous solution.
    /// This mode splits paths of a reduced, fixed-demand network across
    /// workers. Other networks follow the existing sequential solver.
    /// Zero or one worker runs on the calling thread.
    pub fn solve_hydraulics_ordered(
        &mut self,
        workers: usize,
    ) -> Result<SolverResult, SolverError> {
        self.solve_series(false, workers)
    }

    fn solve_series(
        &mut self,
        parallel: bool,
        workers: usize,
    ) -> Result<SolverResult, SolverError> {
        if self
            .solver
            .as_ref()
            .is_none_or(|solver| solver.topology_version != self.network.topology_version)
        {
            self.initialize_hydraulics()?;
        }
        let solver = self.solver.as_ref().unwrap();
        let state = self.state.as_mut().unwrap();
        state.update_with_network_changes(&mut self.network);
        solver.check_versions(&self.network, state)?;

        // Network properties cannot change during a run. Reuse the same
        // assembly indices, geometry and pattern references for every step.
        let network = &self.network;
        let plan = SolvePlan::for_simulation(solver, network, state);
        let patterns = PatternPlan::new(network);
        let times = &network.options.time_options;
        let report_steps = times.duration / times.report_timestep + 1;
        let mut results = SolverResult::new(network.links.len(), network.nodes.len(), report_steps);

        if parallel && plan.tanks.is_empty() && !network.has_pressure_controls() {
            Self::solve_parallel(solver, network, state, &plan, &patterns, &mut results)?;
            self.solved = true;
            return Ok(results);
        } else if parallel {
            warn!(
                "Networks with tanks or pressure controls cannot be solved in parallel, running sequentially"
            );
        }

        if self.time == 0
            && !log::log_enabled!(log::Level::Debug)
            && self.skip_timesteps
            && !network.has_quality()
            && times.duration % times.report_timestep == 0
            && plan
                .ordered(network, state, &patterns, &mut results, workers)
                .is_some()
        {
            self.time = times.duration;
            self.solved = true;
            return Ok(results);
        }

        // Keep the last state intact until convergence, as in run_hydraulics.
        let mut scratch = solver.scratch();
        let mut next = state.clone();
        loop {
            let t = self.time;
            debug!(
                "Running hydraulics at hour: {}:{:02}:{:02}",
                t / 3600,
                (t % 3600) / 60,
                t % 60
            );
            patterns.apply(state, network, t);
            state.apply_controls(network, t);
            next.reset_for_patterns(state);
            next.demands.copy_from_slice(&state.demands);
            if network.options.demand_model == DemandModel::PDA {
                next.demand_flows.copy_from_slice(&state.demand_flows);
            }
            solver.solve_step(network, &mut next, &plan, &mut scratch, None)?;
            std::mem::swap(state, &mut next);
            self.solved = true;
            if t % times.report_timestep == 0 {
                let step = t / times.report_timestep;
                SolverResult::write_report(
                    state,
                    &network.options,
                    &mut results.flows[step],
                    &mut results.heads[step],
                    &mut results.demands[step],
                );
            }
            if Self::advance_time(
                network,
                state,
                &mut self.time,
                self.skip_timesteps,
                !plan.tanks.is_empty(),
            ) == 0
            {
                break;
            }
        }
        Ok(results)
    }

    /// Independent steps all start from the converged time-zero state.
    fn solve_parallel(
        solver: &HydraulicSolver,
        network: &Network,
        state: &mut SolverState,
        plan: &SolvePlan,
        patterns: &PatternPlan,
        results: &mut SolverResult,
    ) -> Result<(), SolverError> {
        patterns.apply(state, network, 0);
        let mut initial = state.clone();
        solver.solve_step(network, &mut initial, plan, &mut solver.scratch(), None)?;
        SolverResult::write_report(
            &initial,
            &network.options,
            &mut results.flows[0],
            &mut results.heads[0],
            &mut results.demands[0],
        );

        let steps = results.flows.len() - 1;
        if steps == 0 {
            return Ok(());
        }
        // All independent reports except time zero use the same starting
        // state. Once every input pattern repeats at the same report offset,
        // the resulting reports repeat exactly, including their warm start.
        let cycle = Self::report_cycle(network).unwrap_or(steps).min(steps);
        let shared_start = if cycle > 1 {
            solver.shared_start(network, &mut initial, plan)
        } else {
            None
        };
        let paired = shared_start.as_ref().map_or(0, |start| {
            let pair = crate::solver::paired::PairedReports {
                solver,
                network,
                plan,
                patterns,
                initial: &initial,
                start,
            };
            pair.solve_prefix(results, cycle)
        });
        // The scalar path handles general networks, a final unpaired
        // report, or a retry if the packed solve hit a bad pivot.
        if paired < cycle {
            let offset = 1 + paired;
            // A Rayon task can process several reports in its own scratch
            // space. Write directly to disjoint rows and propagate the first
            // error in report order, regardless of worker completion order.
            let error = results.flows[offset..=cycle]
                .par_iter_mut()
                .zip(&mut results.heads[offset..=cycle])
                .zip(&mut results.demands[offset..=cycle])
                .enumerate()
                .map_init(
                    || (solver.scratch(), initial.clone()),
                    |(scratch, working), (i, ((flows, heads), demands))| {
                        let time = (i + offset) * network.options.time_options.report_timestep;
                        working.reset_for_patterns(&initial);
                        patterns.apply(working, network, time);
                        solver.solve_step(
                            network,
                            working,
                            plan,
                            scratch,
                            shared_start.as_ref(),
                        )?;
                        SolverResult::write_report(
                            working,
                            &network.options,
                            flows,
                            heads,
                            demands,
                        );
                        Ok(())
                    },
                )
                .find_map_first(Result::err);
            if let Some(err) = error {
                return Err(err);
            }
        }
        if cycle < steps {
            for rows in [&mut results.flows, &mut results.heads, &mut results.demands] {
                let (first, rest) = rows[1..].split_at_mut(cycle);
                rest.par_iter_mut().enumerate().for_each(|(i, row)| {
                    row.copy_from_slice(&first[i % cycle]);
                });
            }
        }
        Ok(())
    }

    /// Number of report intervals until every pattern realigns. A cycle
    /// that overflows usize cannot be used to reduce the simulation.
    fn report_cycle(network: &Network) -> Option<usize> {
        fn gcd(mut a: usize, mut b: usize) -> usize {
            while b != 0 {
                (a, b) = (b, a % b);
            }
            a
        }
        if !network.controls.is_empty() || !network.rules.is_empty() {
            return None;
        }
        let times = &network.options.time_options;
        let mut cycle = 1;
        for pattern in &network.patterns {
            let duration = pattern
                .multipliers
                .len()
                .checked_mul(times.pattern_timestep)?;
            if duration == 0 {
                return None;
            }
            let reports = duration / gcd(duration, times.report_timestep);
            cycle = (cycle / gcd(cycle, reports)).checked_mul(reports)?;
        }
        Some(cycle)
    }

    /// Calculates the time step for the next hydraulic time step.
    /// Returns the time step length in seconds. Returns 0 when the simulation is complete.
    fn calculate_time_step(
        network: &Network,
        state: &SolverState,
        current_time: usize,
        skip_timesteps: bool,
        has_tanks: bool,
    ) -> usize {
        let times = &network.options.time_options;
        let clocktime = (current_time + times.start_clocktime) % (24 * 3600);

        // if there are no controls, tanks, or quality, and the skip_timesteps flag is set, return the report timestep
        if network.controls.is_empty() && !has_tanks && !network.has_quality() && skip_timesteps {
            return times.report_timestep;
        }

        // calculate the time to reach the next report step
        let t_report = times.report_timestep - (current_time % times.report_timestep);
        // calculate the time to reach the next pattern step
        let t_pattern = times.pattern_timestep - (current_time % times.pattern_timestep);

        // calculate the time to reach the next tank level
        let t_tanks = network
            .nodes
            .iter()
            .zip(state.heads.iter())
            .zip(state.demands.iter())
            .map(|((node, head), demand)| {
                let NodeType::Tank(tank) = &node.node_type else {
                    return usize::MAX;
                };
                let level = head - node.elevation;
                tank.time_to_fill_or_drain(level, *demand)
            })
            .min()
            .unwrap_or(usize::MAX);

        // calculate the time to reach the next control event
        let t_controls = network
            .controls
            .iter()
            .map(|control| match &control.condition {
                ControlCondition::Time { seconds } => {
                    if *seconds < current_time {
                        return usize::MAX;
                    }
                    seconds - current_time
                }
                ControlCondition::ClockTime { seconds } => {
                    if *seconds < clocktime {
                        return ((*seconds as i32 - clocktime as i32) + (24 * 3600)) as usize;
                    }
                    seconds - clocktime
                }
                ControlCondition::LowLevel { tank_index, target }
                | ControlCondition::HighLevel { tank_index, target } => {
                    let node = &network.nodes[*tank_index];
                    if let NodeType::Tank(tank) = &node.node_type {
                        let level = state.heads[*tank_index] - node.elevation;
                        tank.time_to_reach_level(level, *target, state.demands[*tank_index])
                    } else {
                        usize::MAX
                    }
                }
                _ => usize::MAX,
            })
            .filter(|&x| x > 0)
            .min()
            .unwrap_or(usize::MAX);

        // return the minimum of the calculated time steps
        *[
            t_report,
            t_pattern,
            t_tanks,
            t_controls,
            times.hydraulic_timestep,
        ]
        .iter()
        .filter(|&x| *x > 0)
        .min()
        .unwrap()
    }

    /// Returns the solved state if it is available, otherwise `None`.
    pub fn solved_state(&self) -> Option<&SolverState> {
        if self.solved {
            self.state.as_ref()
        } else {
            None
        }
    }
}
