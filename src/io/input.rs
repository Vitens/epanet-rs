//! Parser for EPANET `.inp` text files into a [`Network`].

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::str::FromStr;

use hashbrown::HashSet;

use crate::error::*;
use crate::model::control::{Control, ControlCondition};
use crate::model::curve::{Curve, HeadCurve, ValveCurve};
use crate::model::demand::Demand;
use crate::model::junction::Junction;
use crate::model::link::{Link, LinkStatus, LinkType};
use crate::model::network::Network;
use crate::model::node::{Node, NodeType};
use crate::model::options::*;
use crate::model::pattern::Pattern;
use crate::model::pipe::Pipe;
use crate::model::pump::Pump;
use crate::model::reservoir::Reservoir;
use crate::model::rule::*;
use crate::model::tank::Tank;
use crate::model::units::{FlowUnits, PressureUnits, UnitConversion, UnitSystem};
use crate::model::valve::{Valve, ValveType};
use crate::utils::time::parse_time_str;

/// Error type for input parsing operations
#[derive(Debug)]
enum ReadState {
    Junctions,
    Pipes,
    Reservoirs,
    Tanks,
    Demands,
    Valves,
    Pumps,
    Curves,
    Options,
    Patterns,
    Status,
    Times,
    Title,
    Rules,
    Controls,
    Emitters,
    Coordinates,
    Vertices,
    None,
}

impl Network {
    pub fn from_file(file: &str) -> Result<Network, InputError> {
        let mut network = Network::default();
        network.read_file(file)?;
        Ok(network)
    }

    pub fn read_file(&mut self, file: &str) -> Result<(), InputError> {
        let file_extension = file
            .split('.')
            .next_back()
            .ok_or_else(|| {
                InputError::new(format!("Cannot determine file extension for: {}", file))
            })?
            .to_lowercase();

        match file_extension.as_str() {
            "inp" => self.read_inp(file),
            "json" => self.read_json(file),
            "mpk" | "msgpack" => self.read_msgpack(file),
            _ => Err(InputError::new(format!(
                "Unsupported file extension: {}",
                file_extension
            ))),
        }
    }

    pub fn read_msgpack(&mut self, msgpack: &str) -> Result<(), InputError> {
        let file = File::open(msgpack)
            .map_err(|e| InputError::new(format!("Failed to open file '{}': {}", msgpack, e)))?;
        let reader = BufReader::new(file);
        let mut network: Network = rmp_serde::from_read(reader).map_err(|e| {
            InputError::new(format!("Failed to parse msgpack file '{}': {}", msgpack, e))
        })?;

        network.update_links()?;

        *self = network;
        Ok(())
    }

    /// Read a network from a JSON file using serde_json.
    pub fn read_json(&mut self, json: &str) -> Result<(), InputError> {
        let file = File::open(json)
            .map_err(|e| InputError::new(format!("Failed to open file '{}': {}", json, e)))?;
        let reader = BufReader::new(file);
        let mut network: Network = serde_json::from_reader(reader)
            .map_err(|e| InputError::new(format!("Failed to parse JSON file '{}': {}", json, e)))?;

        network.update_links()?;

        *self = network;
        Ok(())
    }

    /// Read a network from an INP file.
    pub fn read_inp(&mut self, inp: &str) -> Result<(), InputError> {
        // set the initial state to none
        let mut state = ReadState::None;
        let mut line_number: usize = 0;

        // The first DEMANDS row for a junction replaces its original demands.
        let mut demands_cleared = HashSet::new();

        // open the INP file
        let file = File::open(inp)
            .map_err(|e| InputError::new(format!("Failed to open file '{}': {}", inp, e)))?;

        // create a new reader
        let mut reader = BufReader::with_capacity(256 * 1024, file);
        let mut line_buffer = String::with_capacity(512);

        // buffer for reading RULES (multiple lines)
        let mut rule_buffer = Vec::new();

        // iterate over the lines in the file
        while reader.read_line(&mut line_buffer)? > 0 {
            line_number += 1;
            let line = line_buffer.trim();

            if line.starts_with(";") || line.is_empty() {
                line_buffer.clear();
                continue;
            }
            if line.starts_with("[") {
                state = match line
                    .split(';')
                    .next()
                    .unwrap()
                    .trim()
                    .to_ascii_uppercase()
                    .as_str()
                {
                    "[TITLE]" => ReadState::Title,
                    "[JUNCTIONS]" => ReadState::Junctions,
                    "[RESERVOIRS]" => ReadState::Reservoirs,
                    "[PIPES]" => ReadState::Pipes,
                    "[DEMANDS]" => ReadState::Demands,
                    "[VALVES]" => ReadState::Valves,
                    "[PUMPS]" => ReadState::Pumps,
                    "[TANKS]" => ReadState::Tanks,
                    "[CURVES]" => ReadState::Curves,
                    "[PATTERNS]" => ReadState::Patterns,
                    "[OPTIONS]" => ReadState::Options,
                    "[STATUS]" => ReadState::Status,
                    "[TIMES]" => ReadState::Times,
                    "[RULES]" => ReadState::Rules,
                    "[EMITTERS]" => ReadState::Emitters,
                    "[CONTROLS]" => ReadState::Controls,
                    "[COORDINATES]" => ReadState::Coordinates,
                    "[VERTICES]" => ReadState::Vertices,
                    _ => ReadState::None,
                }
            } else {
                let result: Result<(), InputError> = match state {
                    ReadState::Title => {
                        self.title = Some(line.trim().into());
                        Ok(())
                    }
                    ReadState::Junctions => self.add_node(self.read_junction(line)?),
                    ReadState::Valves => self.add_link(self.read_valve(line)?),
                    ReadState::Pipes => self.add_link(self.read_pipe(line)?),
                    ReadState::Tanks => self.add_node(self.read_tank(line)?),
                    ReadState::Reservoirs => self.add_node(self.read_reservoir(line)?),
                    ReadState::Pumps => self.add_link(self.read_pump(line)?),
                    ReadState::Curves => self.read_curve(line),
                    ReadState::Demands => self.read_demand(line, &mut demands_cleared),
                    ReadState::Patterns => self.read_pattern(line),
                    ReadState::Emitters => self.read_emitter(line),
                    ReadState::None => {
                        // skip unknown state
                        Ok(())
                    }
                    ReadState::Options => self.read_options(line),
                    ReadState::Times => self.read_times(line),
                    ReadState::Status => self.read_status(line),
                    ReadState::Rules => {
                        rule_buffer.push((line_number, line.to_owned()));
                        Ok(())
                    }
                    ReadState::Controls => self.read_control(line),
                    ReadState::Coordinates => self.read_coordinates(line),
                    ReadState::Vertices => self.read_vertices(line),
                };

                // Add line number context to any error
                result.map_err(|e| e.with_line(line_number).with_context(line.to_string()))?;
            }
            // clear the line buffer
            line_buffer.clear();
        }
        self.read_rules(&rule_buffer)?;
        self.resolve_pattern_indices();
        self.convert_to_standard(&self.options.clone());
        self.update_links()?;

        Ok(())
    }

    fn update_links(&mut self) -> Result<(), InputError> {
        // update link specific statistics (TODO: move to separate method)
        for link in self.links.iter_mut() {
            if let LinkType::Pump(pump) = &mut link.link_type {
                // get the head curve
                if let Some(head_curve_id) = &pump.head_curve_id {
                    let curve_index = self.curve_map.get(head_curve_id).ok_or_else(|| {
                        InputError::new(format!(
                            "Head curve '{}' not found for pump",
                            head_curve_id
                        ))
                    })?;
                    let curve = &self.curves[*curve_index];
                    // assign the head curve to the pump and convert units to standard units (US standard) and CFS
                    pump.head_curve = Some(HeadCurve::new(
                        curve,
                        &self.options.flow_units,
                        &self.options.unit_system,
                    )?);
                }
            }
            if let LinkType::Valve(valve) = &mut link.link_type {
                // PSV/PRV settings are stored as pressure (in feet of head) at the
                // anchor node; the solver adds the elevation at the point of use.
                if valve.valve_type == ValveType::PSV || valve.valve_type == ValveType::PRV {
                    self.contains_pressure_control_valve = true;
                }
                // assign the valve curve to the valve. GPV curves are converted
                // to standard units, while PCV curves are stored as-is because
                // they represent dimensionless percentage relationships.
                if let Some(curve_id) = &valve.curve_id {
                    let curve_index = self.curve_map.get(curve_id).ok_or_else(|| {
                        InputError::new(format!("Curve '{}' not found for valve", curve_id))
                    })?;
                    let curve = &self.curves[*curve_index];
                    match valve.valve_type {
                        ValveType::GPV => {
                            valve.gpv_curve = Some(ValveCurve::new(
                                curve,
                                &self.options.flow_units,
                                &self.options.unit_system,
                            )?);
                        }
                        ValveType::PCV => {
                            valve.pcv_curve = Some(curve.clone());
                        }
                        _ => {}
                    }
                }
            }
            if let LinkType::Pipe(pipe) = &mut link.link_type {
                // convert the minor loss to a coefficient
                pipe.minor_loss =
                    0.02517 * pipe.minor_loss / pipe.diameter.powi(2) / pipe.diameter.powi(2);
            }
            // tank links_to/links_from are maintained by Network::add_link
        }
        Ok(())
    }

    /// Read a junction from a parts iterator
    fn read_junction(&self, line: &str) -> Result<Node, InputError> {
        let mut parts = parse_line(line);
        let id = parts.next().ok_or_missing("junction id")?.into();
        let elevation = parts
            .next()
            .unwrap_or("0")
            .parse_field::<f64>("elevation")?;
        let demand = parts
            .next()
            .and_then(|s| s.parse::<f64>().ok())
            .unwrap_or(0.0);
        let pattern: Option<Box<str>> = parts.next().map(|s| s.into());

        let disabled = parts
            .next()
            .map_or(Ok(false), |s| s.parse_field::<bool>("disabled"))?;

        Ok(Node {
            id,
            elevation,
            node_type: NodeType::Junction(Junction {
                emitter_coefficient: 0.0,
                demands: vec![Demand {
                    basedemand: demand,
                    pattern,
                    pattern_index: None,
                    name: None,
                }],
            }),
            coordinates: None,
            disabled,
        })
    }

    /// Read a reservoir from a parts iterator
    fn read_reservoir(&self, line: &str) -> Result<Node, InputError> {
        let mut parts = parse_line(line);
        let id = parts.next().ok_or_missing("reservoir id")?.into();
        let elevation = parts
            .next()
            .ok_or_missing("elevation")?
            .parse_field::<f64>("elevation")?;
        let pattern: Option<Box<str>> = parts.next().map(|s| s.into());

        Ok(Node {
            id,
            elevation,
            node_type: NodeType::Reservoir(Reservoir {
                head_pattern: pattern,
                head_pattern_index: None,
            }),
            coordinates: None,
            disabled: false,
        })
    }

    fn read_tank(&self, line: &str) -> Result<Node, InputError> {
        let mut parts = parse_line(line);
        let id = parts.next().ok_or_missing("tank id")?.into();
        let elevation = parts
            .next()
            .ok_or_missing("elevation")?
            .parse_field::<f64>("elevation")?;

        // Read as reservoir if no initial level is provided (EPANET edge case)

        let next = parts.next();

        if next.is_none() {
            return Ok(Node {
                id,
                elevation,
                node_type: NodeType::Reservoir(Reservoir {
                    head_pattern: None,
                    head_pattern_index: None,
                }),
                coordinates: None,
                disabled: false,
            });
        }

        let initial_level = next
            .ok_or_missing("initial level")?
            .parse_field::<f64>("initial level")?;
        let min_level = parts
            .next()
            .ok_or_missing("min level")?
            .parse_field::<f64>("min level")?;
        let max_level = parts
            .next()
            .ok_or_missing("max level")?
            .parse_field::<f64>("max level")?;
        let diameter = parts
            .next()
            .ok_or_missing("diameter")?
            .parse_field::<f64>("diameter")?;
        let min_volume = parts
            .next()
            .map(|v| v.parse_field::<f64>("min volume"))
            .transpose()?
            .unwrap_or(0.0);

        // read the volume curve ID (optional, default none. if asterisk, no volume curve)
        let volume_curve_id: Option<Box<str>> = parts
            .next()
            .filter(|&v| v != "*")
            .map(|s| s.to_string().into_boxed_str());

        // read the overflow (optional, default false)
        let overflow = parts
            .next()
            .map(|s| s.to_uppercase() == "YES")
            .unwrap_or(false);

        Ok(Node {
            id,
            elevation,
            node_type: NodeType::Tank(Tank {
                elevation,
                initial_level,
                min_level,
                max_level,
                diameter,
                min_volume,
                volume_curve_id,
                overflow,
                volume_curve: None,
                links_to: Vec::new(),
                links_from: Vec::new(),
            }),
            coordinates: None,
            disabled: false,
        })
    }

    /// Read a valve from a parts iterator
    fn read_valve(&self, line: &str) -> Result<Link, InputError> {
        let mut parts = parse_line(line);

        let id = parts.next().ok_or_missing("valve id")?.into();
        // read the start node
        let start_node: Box<str> = parts.next().ok_or_missing("start node")?.into();
        // read the end node
        let end_node: Box<str> = parts.next().ok_or_missing("end node")?.into();
        // read the diameter
        let diameter = parts
            .next()
            .ok_or_missing("diameter")?
            .parse_field::<f64>("diameter")?;
        // create the link
        let valve_type_str = parts.next().ok_or_missing("valve type")?;
        let valve_type = match valve_type_str.to_uppercase().as_str() {
            "GPV" => ValveType::GPV,
            "TCV" => ValveType::TCV,
            "FCV" => ValveType::FCV,
            "PRV" => ValveType::PRV,
            "PSV" => ValveType::PSV,
            "PBV" => ValveType::PBV,
            "PCV" => ValveType::PCV,
            _ => {
                return Err(InputError::new(format!(
                    "Invalid valve type: {}",
                    valve_type_str
                )));
            }
        };

        // read the setting or curve ID
        let (curve_id, setting) = if valve_type == ValveType::GPV {
            let curve_id = parts.next().map(|s| s.to_string().into_boxed_str());
            (curve_id, 0.0)
        } else {
            let setting = parts
                .next()
                .map(|s| s.parse::<f64>().unwrap_or(0.0))
                .unwrap_or(0.0);
            (None, setting)
        };

        // read the minor loss
        let minor_loss = parts
            .next()
            .map(|s| s.parse::<f64>().unwrap_or(0.0))
            .unwrap_or(0.0);

        // read the PCV curve ID (optional, default none)
        let fcv_curve_id: Option<Box<str>> = parts.next().map(|s| s.to_string().into_boxed_str());
        // overwrite curve ID with FCV curve ID if present
        let curve_id = fcv_curve_id.or(curve_id);

        let start_node_index = *self.node_map.get(&start_node).ok_or_else(|| {
            InputError::new(format!(
                "Start node '{}' not found for valve '{}'",
                start_node, id
            ))
        })?;
        let end_node_index = *self.node_map.get(&end_node).ok_or_else(|| {
            InputError::new(format!(
                "End node '{}' not found for valve '{}'",
                end_node, id
            ))
        })?;

        Ok(Link {
            id,
            start_node: start_node_index,
            end_node: end_node_index,
            start_node_id: start_node,
            end_node_id: end_node,
            link_type: LinkType::Valve(Valve {
                diameter,
                setting,
                curve_id,
                valve_type,
                minor_loss,
                gpv_curve: None,
                pcv_curve: None,
            }),
            initial_status: LinkStatus::Active,
            vertices: None,
        })
    }

    /// Read a pipe from a parts iterator
    fn read_pipe(&self, line: &str) -> Result<Link, InputError> {
        let mut parts = parse_line(line);

        let id = parts.next().ok_or_missing("pipe id")?.into();
        // read the start node
        let start_node: Box<str> = parts.next().ok_or_missing("start node")?.into();
        // read the end node
        let end_node: Box<str> = parts.next().ok_or_missing("end node")?.into();
        // read the length
        let length = parts
            .next()
            .ok_or_missing("length")?
            .parse_field::<f64>("length")?;
        // read the diameter
        let diameter = parts
            .next()
            .ok_or_missing("diameter")?
            .parse_field::<f64>("diameter")?;
        // read the roughness
        let roughness = parts
            .next()
            .ok_or_missing("roughness")?
            .parse_field::<f64>("roughness")?;

        // create the link
        let minor_loss = parts
            .next()
            .map(|s| s.parse::<f64>().unwrap_or(0.0))
            .unwrap_or(0.0);

        // check if the pipe has a status
        let mut status = LinkStatus::Open;
        let mut check_valve = false;

        // Open is the default. Avoid allocating an uppercase copy for these rows.
        if let Some(status_str) = parts.next()
            && !status_str.eq_ignore_ascii_case("open")
        {
            match status_str.to_uppercase().as_str() {
                "CV" => check_valve = true,
                "CLOSED" => status = LinkStatus::Closed,
                _ => {}
            }
        }

        let start_node_index = *self.node_map.get(&start_node).ok_or_else(|| {
            InputError::new(format!(
                "Start node '{}' not found for pipe '{}'",
                start_node, id
            ))
        })?;
        let end_node_index = *self.node_map.get(&end_node).ok_or_else(|| {
            InputError::new(format!(
                "End node '{}' not found for pipe '{}'",
                end_node, id
            ))
        })?;
        let headloss_formula = HeadlossFormula::HazenWilliams;

        Ok(Link {
            id,
            start_node: start_node_index,
            end_node: end_node_index,
            start_node_id: start_node,
            end_node_id: end_node,
            link_type: LinkType::Pipe(Pipe {
                diameter,
                length,
                roughness,
                minor_loss,
                check_valve,
                headloss_formula,
            }),
            initial_status: status,
            vertices: None,
        })
    }

    /// Read a pump from a parts iterator
    fn read_pump(&self, line: &str) -> Result<Link, InputError> {
        let mut parts = parse_line(line);

        let id: Box<str> = parts.next().ok_or_missing("pump id")?.into();
        // read the start node
        let start_node: Box<str> = parts.next().ok_or_missing("start node")?.into();
        // read the end node
        let end_node: Box<str> = parts.next().ok_or_missing("end node")?.into();

        // read the parameters
        let mut parameters = parts;

        let mut speed = 1.0;
        let mut head_curve_id = None;
        let mut power = 0.0;

        // create the link
        let start_node_index = *self.node_map.get(&start_node).ok_or_else(|| {
            InputError::new(format!(
                "Start node '{}' not found for pump '{}'",
                start_node, id
            ))
        })?;
        let end_node_index = *self.node_map.get(&end_node).ok_or_else(|| {
            InputError::new(format!(
                "End node '{}' not found for pump '{}'",
                end_node, id
            ))
        })?;

        while let Some(parameter) = parameters.next() {
            if parameter == ";" {
                continue;
            }
            if let Some(value) = parameters.next() {
                match parameter {
                    "SPEED" => speed = value.parse::<f64>().unwrap_or(1.0),
                    "HEAD" => head_curve_id = Some(value.trim().into()),
                    "POWER" => power = value.parse::<f64>().unwrap_or(0.0),
                    _ => continue,
                }
            }
        }

        Ok(Link {
            id,
            start_node_id: start_node,
            end_node_id: end_node,
            start_node: start_node_index,
            end_node: end_node_index,
            link_type: LinkType::Pump(Pump {
                speed,
                head_curve_id,
                power,
                head_curve: None,
            }),
            initial_status: LinkStatus::Open,
            vertices: None,
        })
    }
    /// Read a curve from a parts iterator
    /// Appends a point to the curve if it already exists, otherwise creates a new curve
    fn read_curve(&mut self, line: &str) -> Result<(), InputError> {
        let mut parts = parse_line(line);

        let id: Box<str> = parts.next().ok_or_missing("curve id")?.into();
        let x = parts
            .next()
            .ok_or_missing("x value")?
            .parse_field::<f64>("x value")?;
        let y = parts
            .next()
            .ok_or_missing("y value")?
            .parse_field::<f64>("y value")?;

        if let Some(&index) = self.curve_map.get(&id) {
            let curve = &mut self.curves[index];
            if let Some(last_x) = curve.x.last()
                && x < *last_x
            {
                return Err(InputError::new(format!(
                    "X values must be in ascending order for curve '{}': {} < {}",
                    id, x, last_x
                )));
            }
            curve.x.push(x);
            curve.y.push(y);
        } else {
            self.curve_map.insert(id.clone(), self.curves.len());
            self.curves.push(Curve {
                id,
                x: vec![x],
                y: vec![y],
            });
        }
        Ok(())
    }

    /// Read a pattern from a parts iterator
    fn read_pattern(&mut self, line: &str) -> Result<(), InputError> {
        let mut parts = parse_line(line);
        let id = parts.next().ok_or_missing("pattern id")?;

        let multipliers: Result<Vec<f64>, InputError> =
            parts.map(|s| s.parse_field::<f64>("multiplier")).collect();
        let multipliers = multipliers?;

        if let Some(&index) = self.pattern_map.get(id) {
            self.patterns[index].multipliers.extend(multipliers);
        } else {
            let id: Box<str> = id.into();
            self.pattern_map.insert(id.clone(), self.patterns.len());
            self.patterns.push(Pattern { id, multipliers });
        }
        Ok(())
    }
    fn read_emitter(&mut self, line: &str) -> Result<(), InputError> {
        let mut parts = parse_line(line);
        let id: Box<str> = parts.next().ok_or_missing("junction id")?.into();
        let coefficient = parts
            .next()
            .ok_or_missing("coefficient")?
            .parse_field::<f64>("coefficient")?;

        let node_index = *self
            .node_map
            .get(&id)
            .ok_or_else(|| InputError::new(format!("Node '{}' not found for EMITTER", id)))?;
        let node = &mut self.nodes[node_index];

        // set the emitter coefficient for the junction
        match &mut node.node_type {
            NodeType::Junction(junction) => {
                junction.emitter_coefficient = coefficient;
                Ok(())
            }
            _ => Err(InputError::new(format!(
                "Emitter can only be set for junctions, but '{}' is not a junction",
                id
            ))),
        }
    }

    /// Read a demand from a parts iterator and set the basedemand for the junction
    fn read_demand(
        &mut self,
        line: &str,
        demands_cleared: &mut HashSet<usize>,
    ) -> Result<(), InputError> {
        let mut parts = parse_line(line);
        let id = parts.next().ok_or_missing("node id")?;
        let demand = parts
            .next()
            .ok_or_missing("demand")?
            .parse_field::<f64>("demand")?;
        let pattern: Option<Box<str>> = parts.next().map(|s| s.into());

        let node_index = *self
            .node_map
            .get(id)
            .ok_or_else(|| InputError::new(format!("Node '{}' not found for demand", id)))?;
        let node = &mut self.nodes[node_index];

        match &mut node.node_type {
            NodeType::Junction(junction) => {
                // clear existing demands as this section replaces the existing demands
                if demands_cleared.insert(node_index) {
                    junction.demands.clear();
                }
                junction.demands.push(Demand {
                    basedemand: demand,
                    pattern,
                    pattern_index: None,
                    name: None,
                });
                Ok(())
            }
            _ => Err(InputError::new(format!(
                "Demand can only be set for junctions, but '{}' is not a junction",
                id
            ))),
        }
    }
    /// Read the options from a parts iterator
    fn read_options(&mut self, line: &str) -> Result<(), InputError> {
        let mut parts = parse_line(line);

        let option = parts
            .next()
            .ok_or_missing("option name")?
            .trim()
            .to_uppercase();
        let value = parts.next().ok_or_missing("option value")?;

        match option.as_str() {
            "UNITS" => {
                // set the flow units
                if value.trim().to_uppercase() == "SI" {
                    self.options.flow_units = FlowUnits::LPS;
                } else if value.trim().to_uppercase() == "US" {
                    self.options.flow_units = FlowUnits::CFS;
                } else {
                    self.options.flow_units = FlowUnits::from_str(value)
                        .map_err(|_| InputError::new(format!("Invalid flow units: {}", value)))?;
                }

                // set the unit system based on the flow units
                self.options.unit_system = match self.options.flow_units {
                    FlowUnits::CFS
                    | FlowUnits::GPM
                    | FlowUnits::MGD
                    | FlowUnits::IMGD
                    | FlowUnits::AFD => UnitSystem::US,
                    FlowUnits::LPS
                    | FlowUnits::LPM
                    | FlowUnits::MLD
                    | FlowUnits::CMS
                    | FlowUnits::CMH
                    | FlowUnits::CMD => UnitSystem::SI,
                };
                // set the default pressure units based on the unit system
                self.options.pressure_units = match self.options.unit_system {
                    UnitSystem::US => PressureUnits::PSI,
                    UnitSystem::SI => PressureUnits::METERS,
                }
            }
            "DEMAND" => {
                let next_part = value.trim().to_uppercase();
                if next_part == "MULTIPLIER" {
                    self.options.demand_multiplier = parts
                        .next()
                        .ok_or_missing("demand multiplier value")?
                        .parse_field::<f64>("demand multiplier")?;
                } else if let Some(model) = parts.next() {
                    if model.trim().to_uppercase() == "PDA" {
                        self.options.demand_model = DemandModel::PDA;
                    } else if model.trim().to_uppercase() == "DDA" {
                        self.options.demand_model = DemandModel::DDA;
                    } else {
                        return Err(InputError::new(format!("Invalid demand model: {}", model)));
                    }
                }
            }
            "EMITTER" => {
                let next_part = value.trim().to_uppercase();
                if next_part == "EXPONENT" {
                    self.options.emitter_exponent = 1.0
                        / parts
                            .next()
                            .ok_or_missing("emitter exponent value")?
                            .parse_field::<f64>("emitter exponent")?;
                } else {
                    return Err(InputError::new(format!(
                        "Invalid emitter option: {}",
                        value
                    )));
                }
            }
            "HEADLOSS" => {
                self.options.headloss_formula = match value.to_uppercase().as_str() {
                    "H-W" => HeadlossFormula::HazenWilliams,
                    "D-W" => HeadlossFormula::DarcyWeisbach,
                    "C-M" => HeadlossFormula::ChezyManning,
                    _ => {
                        return Err(InputError::new(format!(
                            "Invalid headloss formula: {}",
                            value
                        )));
                    }
                };
                // apply the headloss formula to the pipes
                for link in self.links.iter_mut() {
                    if let LinkType::Pipe(pipe) = &mut link.link_type {
                        pipe.headloss_formula = self.options.headloss_formula;
                    }
                }
            }
            "PRESSURE" => {
                // Handle "Pressure Exponent" as a separate option (skip if not a valid pressure unit)
                if let Ok(units) = PressureUnits::from_str(value) {
                    self.options.pressure_units = units;
                } else if value.trim().to_uppercase() == "EXPONENT" {
                    self.options.pressure_exponent = parts
                        .next()
                        .ok_or_missing("pressure exponent value")?
                        .parse_field::<f64>("pressure exponent")?;
                } else {
                    return Err(InputError::new(format!(
                        "Invalid pressure option: {}",
                        value
                    )));
                }
                // Otherwise it's likely "Pressure Exponent" or similar - ignore
            }
            "VISCOSITY" => {
                let viscosity = value.parse_field::<f64>("viscosity")?;
                if viscosity <= 0.0 {
                    return Err(InputError::new(format!(
                        "Invalid viscosity: {} (must be greater than 0)",
                        value
                    )));
                }
                self.options.viscosity = viscosity;
            }
            "TRIALS" => {
                self.options.max_trials = value.parse_field::<usize>("trials")?;
            }
            "ACCURACY" => {
                self.options.accuracy = value.parse_field::<f64>("accuracy")?;
                // clamp the accuracy between 1e-5 and 1e-1 (same as EPANET)
                self.options.accuracy = self.options.accuracy.clamp(1e-5, 1e-1);
            }
            "CHECKFREQ" => {
                self.options.check_frequency = value.parse_field::<usize>("check frequency")?;
            }
            "MAXCHECK" => {
                self.options.max_check = value.parse_field::<usize>("max check")?;
            }
            "FLOWCHANGE" => {
                self.options.max_flow_change = Some(value.parse_field::<f64>("flow change")?);
            }
            "PATTERN" => {
                self.options.pattern = Some(value.into());
            }
            "MINIMUM" => {
                let next_part = value.trim().to_uppercase();
                if next_part == "PRESSURE" {
                    self.options.minimum_pressure = parts
                        .next()
                        .ok_or_missing("minimum pressure value")?
                        .parse_field::<f64>("minimum pressure")?;
                } else {
                    return Err(InputError::new(format!(
                        "Invalid minimum pressure option: {}",
                        value
                    )));
                }
            }
            "DAMPLIMIT" => {
                self.options.damping_limit = value.parse_field::<f64>("damping limit")?;
            }
            "REQUIRED" => {
                let next_part = value.trim().to_uppercase();
                if next_part == "PRESSURE" {
                    self.options.required_pressure = parts
                        .next()
                        .ok_or_missing("required pressure value")?
                        .parse_field::<f64>("required pressure")?;
                } else {
                    return Err(InputError::new(format!(
                        "Invalid required pressure option: {}",
                        value
                    )));
                }
            }
            _ => (),
        }
        Ok(())
    }

    fn read_times(&mut self, line: &str) -> Result<(), InputError> {
        let mut parts = parse_line(line);
        // read the time option name
        let mut time_option = parts.next().ok_or_missing("time option")?.to_uppercase();

        if time_option == "STATISTIC" {
            return Ok(());
        }

        // if the next part is not a number, append it to the time option
        let mut duration = parts.next().ok_or_missing("duration")?;

        // if the duration is not a number and does not contain ":", append it to the time option
        if duration.parse::<f64>().is_err() && !duration.contains(":") {
            time_option += " ";
            time_option += &duration.to_uppercase();
            duration = parts.next().ok_or_missing("duration value")?;
        }

        let time_units = parts.next();
        let seconds = parse_time_str(duration, time_units)?;

        // assign the duration to the time options
        match time_option.as_str() {
            "DURATION" => self.options.time_options.duration = seconds,
            "HYDRAULIC TIMESTEP" => self.options.time_options.hydraulic_timestep = seconds,
            "RULE TIMESTEP" => self.options.time_options.rule_timestep = seconds,
            "PATTERN TIMESTEP" => self.options.time_options.pattern_timestep = seconds,
            "REPORT TIMESTEP" => self.options.time_options.report_timestep = seconds,
            "PATTERN START" => self.options.time_options.pattern_start = seconds,
            "START CLOCKTIME" => self.options.time_options.start_clocktime = seconds,
            _ => (),
        }
        Ok(())
    }

    /// Resolve references after reading all sections. Blanks and comments are
    /// allowed anywhere in a rule, including between its action clauses.
    fn read_rules(&mut self, lines: &[(usize, String)]) -> Result<(), InputError> {
        for block in lines.chunk_by(|_, (_, next)| {
            !next
                .split_whitespace()
                .next()
                .is_some_and(|s| s.eq_ignore_ascii_case("RULE"))
        }) {
            let (number, header) = &block[0];
            let mut fields = parse_line(header);
            if !fields
                .next()
                .is_some_and(|s| s.eq_ignore_ascii_case("RULE"))
            {
                return Err(InputError::new("Expected RULE")
                    .with_line(*number)
                    .with_context(header));
            }
            let id = fields
                .next()
                .ok_or_else(|| InputError::new("Missing RULE id").with_line(*number))?;
            if fields.next().is_some() {
                return Err(InputError::new("Expected a single RULE id").with_line(*number));
            }
            let mut rule = Rule {
                id: id.into(),
                conditions: Vec::new(),
                actions: Vec::new(),
                priority: None,
                disabled: false,
            };
            for (n, line) in &block[1..] {
                self.read_rule_clause(&mut rule, line)
                    .map_err(|e| e.with_line(*n).with_context(line))?;
            }
            if rule.actions.is_empty() {
                return Err(InputError::new("Rule requires IF and THEN clauses")
                    .with_line(*number)
                    .with_context(header));
            }
            self.add_rule(rule)
                .map_err(|e| e.with_line(*number).with_context(header))?;
        }
        Ok(())
    }

    fn read_rule_clause(&self, rule: &mut Rule, line: &str) -> Result<(), InputError> {
        let mut parts = parse_line(line);
        let keyword = parts
            .next()
            .ok_or_missing("rule clause")?
            .to_ascii_uppercase();
        let has_if = !rule.conditions.is_empty();
        let has_then = !rule.actions.is_empty();
        let in_else = rule.actions.last().is_some_and(|a| a.default_active);
        if rule.disabled || (rule.priority.is_some() && keyword != "DISABLED") {
            return Err(InputError::new("Unexpected clause after end of rule"));
        }
        match keyword.as_str() {
            "IF" if !has_if => rule.conditions.push(self.read_rule_condition(line)?),
            "OR" | "AND" if has_if && !has_then => {
                rule.conditions.push(self.read_rule_condition(line)?)
            }
            "THEN" if has_if && !has_then => rule.actions.push(self.read_rule_action(line, false)?),
            "ELSE" if has_then && !in_else => rule.actions.push(self.read_rule_action(line, true)?),
            "AND" if has_then => rule.actions.push(self.read_rule_action(line, in_else)?),
            "PRIORITY" if has_then => {
                let priority = parts
                    .next()
                    .ok_or_missing("priority")?
                    .parse_field::<f64>("priority")?;
                if !priority.is_finite() || parts.next().is_some() {
                    return Err(InputError::new("Invalid rule priority"));
                }
                rule.priority = Some(priority);
            }
            "DISABLED" if has_then && parts.next().is_none() => rule.disabled = true,
            _ => {
                return Err(InputError::new(format!(
                    "Invalid or misplaced rule clause: {keyword}"
                )));
            }
        }
        Ok(())
    }

    fn rule_link(&self, kind: &str, id: &str) -> Result<&Link, InputError> {
        let index = self
            .link_map
            .get(id)
            .ok_or_else(|| InputError::new(format!("Unknown rule link '{id}'")))?;
        let link = &self.links[*index];
        match (kind, &link.link_type) {
            ("LINK", _)
            | ("PIPE", LinkType::Pipe(_))
            | ("PUMP", LinkType::Pump(_))
            | ("VALVE", LinkType::Valve(_)) => Ok(link),
            _ => Err(InputError::new(format!(
                "Rule target '{id}' is not a {kind}"
            ))),
        }
    }

    fn read_rule_action(&self, line: &str, else_action: bool) -> Result<RuleAction, InputError> {
        let fields: Vec<_> = parse_line(line).collect();
        let [_, kind, id, attribute, relation, value] = fields.as_slice() else {
            return Err(InputError::new("Expected a link, attribute, IS and value"));
        };
        let link = self.rule_link(&kind.to_ascii_uppercase(), id)?;
        if matches!(&link.link_type, LinkType::Pipe(p) if p.check_valve) {
            return Err(InputError::new("Cannot control a check valve"));
        }
        if !relation.eq_ignore_ascii_case("IS") && *relation != "=" {
            return Err(InputError::new("Expected IS or = in rule action"));
        }
        let (setting, status) = match attribute.to_ascii_uppercase().as_str() {
            "STATUS" => {
                let status = LinkStatus::from_str(value, false)?;
                if status == LinkStatus::Active && !matches!(link.link_type, LinkType::Valve(_)) {
                    return Err(InputError::new("ACTIVE requires a valve"));
                }
                (None, Some(status))
            }
            "SETTING" => {
                let x = value.parse_field::<f64>("rule setting")?;
                if !x.is_finite() || x < 0.0 {
                    return Err(InputError::new("Invalid rule setting"));
                }
                match &link.link_type {
                    LinkType::Pipe(_) => (
                        None,
                        Some(if x == 0.0 {
                            LinkStatus::Closed
                        } else {
                            LinkStatus::Open
                        }),
                    ),
                    LinkType::Valve(v) if v.valve_type == ValveType::GPV => {
                        return Err(InputError::new("Cannot change a GPV setting"));
                    }
                    _ => (Some(x), None),
                }
            }
            _ => return Err(InputError::new("Expected STATUS or SETTING")),
        };
        Ok(RuleAction {
            link_id: (*id).into(),
            setting,
            status,
            default_active: else_action,
        })
    }

    fn read_rule_condition(&self, line: &str) -> Result<RuleCondition, InputError> {
        let mut parts = parse_line(line);
        let operator = match parts
            .next()
            .ok_or_missing("operator")?
            .to_ascii_uppercase()
            .as_str()
        {
            "IF" | "AND" => RuleConditionOperator::And,
            "OR" => RuleConditionOperator::Or,
            _ => return Err(InputError::new("Invalid rule operator")),
        };
        let kind = parts
            .next()
            .ok_or_missing("rule object")?
            .to_ascii_uppercase();
        let target = match kind.as_str() {
            "SYSTEM" => {
                let attribute = parts
                    .next()
                    .ok_or_missing("system attribute")?
                    .parse()
                    .map_err(|_| InputError::new("Invalid system attribute"))?;
                RuleConditionTarget::System { attribute }
            }
            "NODE" | "JUNCTION" | "JUNC" | "RESERVOIR" | "RESERV" | "TANK" => {
                let id = parts.next().ok_or_missing("node id")?;
                let index = self
                    .node_map
                    .get(id)
                    .ok_or_else(|| InputError::new(format!("Unknown rule node '{id}'")))?;
                let node = &self.nodes[*index].node_type;
                match (kind.as_str(), node) {
                    ("NODE", _)
                    | ("JUNCTION" | "JUNC", NodeType::Junction(_))
                    | ("RESERVOIR" | "RESERV", NodeType::Reservoir(_))
                    | ("TANK", NodeType::Tank(_)) => {}
                    _ => {
                        return Err(InputError::new(format!(
                            "Rule target '{id}' is not a {kind}"
                        )));
                    }
                }
                let attr = parts.next().ok_or_missing("node attribute")?;
                if let Ok(attribute) = attr.parse::<TankAttribute>() {
                    if !matches!(node, NodeType::Tank(_)) {
                        return Err(InputError::new("Tank attribute requires a tank"));
                    }
                    RuleConditionTarget::Tank {
                        id: id.into(),
                        attribute,
                    }
                } else {
                    let attribute = attr
                        .parse()
                        .map_err(|_| InputError::new("Invalid node attribute"))?;
                    RuleConditionTarget::Node {
                        id: id.into(),
                        attribute,
                    }
                }
            }
            "LINK" | "PIPE" | "VALVE" | "PUMP" => {
                let id = parts.next().ok_or_missing("link id")?;
                self.rule_link(&kind, id)?;
                let attribute = parts
                    .next()
                    .ok_or_missing("link attribute")?
                    .parse()
                    .map_err(|_| InputError::new("Invalid link attribute"))?;
                RuleConditionTarget::Link {
                    id: id.into(),
                    attribute,
                }
            }
            _ => return Err(InputError::new("Invalid rule condition target")),
        };
        let relation = parts.next().ok_or_missing("comparison")?;
        let mut comparison: ComparisonOperator = relation
            .to_ascii_uppercase()
            .parse()
            .map_err(|_| InputError::new("Invalid rule comparison"))?;
        let mut token = parts.next().ok_or_missing("condition value")?;
        if relation.eq_ignore_ascii_case("IS") && token.eq_ignore_ascii_case("NOT") {
            comparison = ComparisonOperator::Ne;
            token = parts.next().ok_or_missing("condition value")?;
        }
        let value = match target {
            RuleConditionTarget::System {
                attribute: SystemAttribute::Time | SystemAttribute::ClockTime,
            } => ConditionValue::Time(parse_time_str(token, parts.next())?),
            RuleConditionTarget::Link {
                attribute: LinkAttribute::Status,
                ..
            } => {
                if !matches!(comparison, ComparisonOperator::Eq | ComparisonOperator::Ne) {
                    return Err(InputError::new("Status requires equality or inequality"));
                }
                ConditionValue::Status(LinkStatus::from_str(token, false)?)
            }
            _ => {
                let x = token.parse_field::<f64>("rule threshold")?;
                if !x.is_finite() {
                    return Err(InputError::new("Invalid rule threshold"));
                }
                ConditionValue::Number(x)
            }
        };
        if parts.next().is_some() {
            return Err(InputError::new("Unexpected text after rule condition"));
        }
        Ok(RuleCondition {
            operator,
            target,
            comparison,
            value,
        })
    }

    fn read_control(&mut self, line: &str) -> Result<(), InputError> {
        let mut parts = parse_line(line);

        // Skip "LINK" keyword
        let first = parts
            .next()
            .ok_or_missing("control keyword")?
            .to_uppercase();
        if first != "LINK" {
            return Ok(());
        }

        // Read link id
        let link_id: Box<str> = parts.next().ok_or_missing("link id")?.into();

        // Read status or setting
        let status_or_setting = parts.next().ok_or_missing("status or setting")?;
        let (status, setting) = if let Ok(value) = status_or_setting.parse::<f64>() {
            (None, Some(value))
        } else {
            (Some(LinkStatus::from_str(status_or_setting, false)?), None)
        };

        // Skip "IF" keyword
        parts.next();

        // Read condition type
        let condition_type = parts.next().ok_or_missing("condition type")?.to_uppercase();

        let condition = match condition_type.as_str() {
            "NODE" => {
                let node_id: Box<str> = parts.next().ok_or_missing("node id")?.into();
                let above_below = parts.next().ok_or_missing("ABOVE or BELOW")?;
                let above = above_below.to_uppercase() == "ABOVE";
                let value = parts
                    .next()
                    .ok_or_missing("pressure value")?
                    .parse_field::<f64>("pressure value")?;

                // get node index
                let node_index = *self.node_map.get(&node_id).ok_or_else(|| {
                    InputError::new(format!("Node '{}' not found for control", node_id))
                })?;
                let node = &self.nodes[node_index];
                let is_tank = matches!(node.node_type, NodeType::Tank(_));

                match (is_tank, above) {
                    (true, true) => ControlCondition::HighLevel {
                        tank_index: node_index,
                        target: value,
                    },
                    (true, false) => ControlCondition::LowLevel {
                        tank_index: node_index,
                        target: value,
                    },
                    (false, true) => ControlCondition::HighPressure {
                        node_index,
                        target: value,
                    },
                    (false, false) => ControlCondition::LowPressure {
                        node_index,
                        target: value,
                    },
                }
            }
            "TIME" => {
                let time_str = parts.next().ok_or_missing("time value")?;
                let seconds = parse_time_str(time_str, parts.next())?;
                ControlCondition::Time { seconds }
            }
            "CLOCKTIME" => {
                let time_str = parts.next().ok_or_missing("clock time value")?;
                let seconds = parse_time_str(time_str, parts.next())?;
                ControlCondition::ClockTime { seconds }
            }
            _ => {
                return Err(InputError::new(format!(
                    "Invalid control condition type: {}",
                    condition_type
                )));
            }
        };

        self.controls.push(Control {
            condition,
            link_id,
            setting,
            status,
        });
        Ok(())
    }

    fn read_status(&mut self, line: &str) -> Result<(), InputError> {
        let mut parts = parse_line(line);
        let id: &str = parts.next().ok_or_missing("link id")?;
        let status: &str = parts.next().ok_or_missing("status")?;

        // get the corresponding link type
        let link_index = *self
            .link_map
            .get(id)
            .ok_or_else(|| InputError::new(format!("Link '{}' not found for status", id)))?;
        let link = &mut self.links[link_index];

        if let Ok(setting) = status.parse::<f64>() {
            match &mut link.link_type {
                LinkType::Valve(valve) => valve.setting = setting,
                LinkType::Pump(pump) => pump.speed = setting,
                _ => {
                    return Err(InputError::new(format!(
                        "Status/setting can only be set for valves and pumps, not link '{}'",
                        id
                    )));
                }
            }
        } else {
            // if the link is a valve, set the status as fixed open or fixed closed
            let is_valve = matches!(link.link_type, LinkType::Valve(_));
            link.initial_status = LinkStatus::from_str(status, is_valve)?;
        }
        Ok(())
    }

    fn read_coordinates(&mut self, line: &str) -> Result<(), InputError> {
        let mut parts = parse_line(line);
        let id: Box<str> = parts.next().ok_or_missing("node id")?.into();
        let x = parts
            .next()
            .ok_or_missing("x coordinate")?
            .parse_field::<f64>("x coordinate")?;
        let y = parts
            .next()
            .ok_or_missing("y coordinate")?
            .parse_field::<f64>("y coordinate")?;
        let node_index = *self
            .node_map
            .get(&id)
            .ok_or_else(|| InputError::new(format!("Node '{}' not found for coordinates", id)))?;
        self.nodes[node_index].coordinates = Some((x, y));
        Ok(())
    }

    fn read_vertices(&mut self, line: &str) -> Result<(), InputError> {
        let mut parts = parse_line(line);
        let id: Box<str> = parts.next().ok_or_missing("link id")?.into();
        let x = parts
            .next()
            .ok_or_missing("x coordinate")?
            .parse_field::<f64>("x coordinate")?;
        let y = parts
            .next()
            .ok_or_missing("y coordinate")?
            .parse_field::<f64>("y coordinate")?;
        let link_index = *self
            .link_map
            .get(&id)
            .ok_or_else(|| InputError::new(format!("Link '{}' not found for vertices", id)))?;

        if let Some(vertices) = &mut self.links[link_index].vertices {
            vertices.push((x, y));
        } else {
            self.links[link_index].vertices = Some(vec![(x, y)]);
        }

        Ok(())
    }
}

/// Strip comments (after ';') from a line and split into whitespace-separated parts
#[inline]
fn parse_line(line: &str) -> impl Iterator<Item = &str> {
    let fields = line.split_once(';').map_or(line, |(fields, _)| fields);
    // Rust's ASCII splitter excludes vertical tabs. Keep the full whitespace
    // rules for those and for lines containing non-ASCII characters.
    if fields.is_ascii() && !fields.contains('\x0b') {
        rayon::iter::Either::Left(fields.split_ascii_whitespace())
    } else {
        rayon::iter::Either::Right(fields.split_whitespace())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_line_whitespace_and_comments() {
        for line in ["J\t1  2;comment", "J\x0b1 2", "J\u{2003}1 2;comment"] {
            assert!(parse_line(line).eq(["J", "1", "2"]));
        }
    }

    /// Helper to create a network with default options for testing.
    /// If `with_nodes` is true, adds two default nodes: "N1" (junction) and "N2" (junction) and link L1 between them.
    fn test_network(with_nodes: bool) -> Network {
        let mut network = Network::default();
        if with_nodes {
            network
                .add_node(Node {
                    id: "N1".into(),
                    elevation: 0.0,
                    node_type: NodeType::Junction(Junction {
                        demands: vec![Demand {
                            basedemand: 0.0,
                            pattern: None,
                            pattern_index: None,
                            name: None,
                        }],
                        emitter_coefficient: 0.0,
                    }),
                    coordinates: None,
                    disabled: false,
                })
                .unwrap();
            network
                .add_node(Node {
                    id: "N2".into(),
                    elevation: 0.0,
                    node_type: NodeType::Junction(Junction {
                        demands: vec![Demand {
                            basedemand: 0.0,
                            pattern: None,
                            pattern_index: None,
                            name: None,
                        }],
                        emitter_coefficient: 0.0,
                    }),
                    coordinates: None,
                    disabled: false,
                })
                .unwrap();
            network
                .add_link(Link {
                    id: "L1".into(),
                    link_type: LinkType::Pipe(Pipe {
                        length: 100.0,
                        diameter: 12.0,
                        roughness: 100.0,
                        check_valve: false,
                        headloss_formula: HeadlossFormula::HazenWilliams,
                        minor_loss: 0.0,
                    }),
                    start_node: 0,
                    end_node: 1,
                    start_node_id: "N1".into(),
                    end_node_id: "N2".into(),
                    initial_status: LinkStatus::Open,
                    vertices: None,
                })
                .unwrap();
        }
        network
    }

    // ==================== Junction Tests ====================

    #[test]
    fn test_read_junction_basic() {
        let network = test_network(false);
        let node = network.read_junction("J1  100.5  25.0").unwrap();

        assert_eq!(&*node.id, "J1");
        assert_eq!(node.elevation, 100.5);

        let NodeType::Junction(junction) = &node.node_type else {
            panic!("Expected Junction node type");
        };

        assert_eq!(junction.demands[0].basedemand, 25.0);
        assert!(junction.demands[0].pattern.is_none());
    }

    #[test]
    fn test_read_junction_with_pattern() {
        let network = test_network(false);
        let node = network.read_junction("J2  50.0  100.0  PAT1").unwrap();

        assert_eq!(&*node.id, "J2");
        assert_eq!(node.elevation, 50.0);

        let NodeType::Junction(junction) = &node.node_type else {
            panic!("Expected Junction node type");
        };

        assert_eq!(junction.demands[0].basedemand, 100.0);
        assert_eq!(junction.demands[0].pattern.as_deref(), Some("PAT1"));
    }

    #[test]
    fn test_read_junction_with_comment() {
        let network = test_network(false);
        // Pattern field contains semicolon (comment marker) - should be ignored
        let node = network.read_junction("J3  75.0  50.0  ;comment").unwrap();

        let NodeType::Junction(junction) = &node.node_type else {
            panic!("Expected Junction node type");
        };

        assert!(junction.demands[0].pattern.is_none());
    }

    #[test]
    fn test_read_junction_missing_demand() {
        let network = test_network(false);
        // Only ID and elevation provided - demand should default to 0.0
        let node = network.read_junction("J4  200.0").unwrap();

        let NodeType::Junction(junction) = &node.node_type else {
            panic!("Expected Junction node type");
        };

        assert_eq!(junction.demands[0].basedemand, 0.0);
    }
    // ==================== Valve Tests ====================

    #[test]
    fn test_read_valve_basic() {
        let network = test_network(true);
        let valve = network
            .read_valve("V1  N1  N2 12.0 PRV 50.0  100.0")
            .unwrap();

        assert_eq!(&*valve.id, "V1");
        let LinkType::Valve(valve) = &valve.link_type else {
            panic!("Expected Valve link type");
        };

        assert_eq!(valve.valve_type, ValveType::PRV);
        assert_eq!(valve.diameter, 12.0);
        assert_eq!(valve.setting, 50.0);
        assert_eq!(valve.minor_loss, 100.0);
    }

    #[test]
    fn test_read_valve_gpv() {
        let network = test_network(true);
        let valve = network
            .read_valve("V2  N1  N2 12.0 GPV GPV_CURVE  100.0")
            .unwrap();

        assert_eq!(&*valve.id, "V2");
        let LinkType::Valve(valve) = &valve.link_type else {
            panic!("Expected Valve link type");
        };
        assert_eq!(valve.valve_type, ValveType::GPV);
        assert_eq!(valve.curve_id.as_deref(), Some("GPV_CURVE"));
    }

    #[test]
    fn test_read_valve_fcv() {
        let network = test_network(true);
        let valve = network
            .read_valve("V3  N1  N2 12.0 FCV 50.0  100.0 FCV_CURVE")
            .unwrap();

        assert_eq!(&*valve.id, "V3");
        let LinkType::Valve(valve) = &valve.link_type else {
            panic!("Expected Valve link type");
        };
        assert_eq!(valve.valve_type, ValveType::FCV);
        assert_eq!(valve.diameter, 12.0);
        assert_eq!(valve.setting, 50.0);
        assert_eq!(valve.minor_loss, 100.0);
        assert_eq!(valve.curve_id.as_deref(), Some("FCV_CURVE"));
    }

    // ==================== Reservoir Tests ====================

    #[test]
    fn test_read_reservoir_basic() {
        let network = test_network(false);
        let node = network.read_reservoir("RES1  150.0").unwrap();

        assert_eq!(&*node.id, "RES1");
        assert_eq!(node.elevation, 150.0);

        let NodeType::Reservoir(reservoir) = &node.node_type else {
            panic!("Expected Reservoir node type");
        };

        assert!(reservoir.head_pattern.is_none());
    }

    #[test]
    fn test_read_reservoir_with_pattern() {
        let network = test_network(false);
        let node = network
            .read_reservoir("RES2  200.0  HEADPAT; comment")
            .unwrap();

        let NodeType::Reservoir(reservoir) = &node.node_type else {
            panic!("Expected Reservoir node type");
        };

        assert_eq!(reservoir.head_pattern.as_deref(), Some("HEADPAT"));
    }

    // ==================== Pipe Tests ====================

    #[test]
    fn test_read_pipe_basic() {
        let network = test_network(true);

        let link = network
            .read_pipe("P1  N2  N1  1000.0  12.0  100.0  0.0")
            .unwrap();

        assert_eq!(&*link.id, "P1");
        assert_eq!(link.start_node, 1);
        assert_eq!(link.end_node, 0);
        assert_eq!(link.initial_status, LinkStatus::Open);

        let LinkType::Pipe(pipe) = &link.link_type else {
            panic!("Expected Pipe link type");
        };

        assert_eq!(pipe.length, 1000.0);
        assert_eq!(pipe.diameter, 12.0);
        assert_eq!(pipe.roughness, 100.0);
        assert!(!pipe.check_valve);
    }

    #[test]
    fn test_read_pipe_with_check_valve() {
        let network = test_network(true);

        let link = network
            .read_pipe("P2  N1  N2  500.0  8.0  120.0  0.0  CV")
            .unwrap();

        let LinkType::Pipe(pipe) = &link.link_type else {
            panic!("Expected Pipe link type");
        };

        assert!(pipe.check_valve);
    }

    #[test]
    fn test_read_pipe_closed() {
        let network = test_network(true);

        let link = network
            .read_pipe("P3  N1  N2  200.0  6.0  110.0  0.0  CLOSED")
            .unwrap();

        assert_eq!(link.initial_status, LinkStatus::Closed);
    }
    // ==================== Tank Tests ====================

    #[test]
    fn test_read_tank_basic() {
        let network = test_network(false);
        let node = network
            .read_tank("T1  100  15  5  25  120  0  *  Yes")
            .unwrap();

        let NodeType::Tank(tank) = &node.node_type else {
            panic!("Expected Tank node type");
        };

        assert_eq!(node.elevation, 100.0);
        assert_eq!(tank.initial_level, 15.0);
        assert_eq!(tank.min_level, 5.0);
        assert_eq!(tank.max_level, 25.0);
        assert_eq!(tank.diameter, 120.0);
        assert_eq!(tank.min_volume, 0.0);
        assert!(tank.volume_curve_id.is_none());
        assert!(tank.overflow);
    }
    #[test]
    fn test_read_tank_with_volume_curve() {
        let network = test_network(false);
        let node = network
            .read_tank("T2  100  15  5  25  120  0  VOLCURVE")
            .unwrap();

        let NodeType::Tank(tank) = &node.node_type else {
            panic!("Expected Tank node type");
        };
        assert_eq!(tank.volume_curve_id.as_deref(), Some("VOLCURVE"));
        assert!(!tank.overflow);
    }

    #[test]
    fn test_read_tank_as_reservoir() {
        let network = test_network(false);
        let node = network.read_tank("T3  100").unwrap();

        let NodeType::Reservoir(_reservoir) = &node.node_type else {
            panic!("Expected Reservoir node type");
        };
        assert_eq!(node.elevation, 100.0);
    }

    // ==================== Pump Tests ====================

    #[test]
    fn test_read_pump_with_head_curve() {
        let network = test_network(true);

        let link = network.read_pump("PUMP1  N1  N2  HEAD CURVE1").unwrap();

        assert_eq!(&*link.id, "PUMP1");
        assert_eq!(link.initial_status, LinkStatus::Open);

        let LinkType::Pump(pump) = &link.link_type else {
            panic!("Expected Pump link type");
        };

        assert_eq!(pump.head_curve_id, Some("CURVE1".into()));
        assert_eq!(pump.speed, 1.0); // default speed
    }

    #[test]
    fn test_read_pump_with_speed() {
        let network = test_network(true);

        let link = network
            .read_pump("PUMP2  N1  N2  HEAD C1  SPEED 1.5")
            .unwrap();

        let LinkType::Pump(pump) = &link.link_type else {
            panic!("Expected Pump link type");
        };

        assert_eq!(pump.speed, 1.5);
        assert_eq!(pump.head_curve_id, Some("C1".into()));
    }

    #[test]
    fn test_read_pump_with_power() {
        let network = test_network(true);
        let link = network
            .read_pump("PUMP3  N1  N2  HEAD C1  POWER 100.0")
            .unwrap();

        let LinkType::Pump(pump) = &link.link_type else {
            panic!("Expected Pump link type");
        };
        assert_eq!(pump.power, 100.0);
    }

    // ==================== Curve Tests ====================

    #[test]
    fn test_read_curve_single_point() {
        let mut network = test_network(false);
        network.read_curve("CURVE1  100.0  50.0").unwrap();

        let &index = network.curve_map.get("CURVE1").unwrap();
        let curve = &network.curves[index];
        assert_eq!(curve.x, vec![100.0]);
        assert_eq!(curve.y, vec![50.0]);
    }

    #[test]
    fn test_read_curve_multiple_points() {
        let mut network = test_network(false);
        network.read_curve("CURVE2  0.0  100.0").unwrap();
        network.read_curve("CURVE2  50.0  75.0").unwrap();
        network.read_curve("CURVE2  100.0  25.0").unwrap();

        let &index = network.curve_map.get("CURVE2").unwrap();
        let curve = &network.curves[index];
        assert_eq!(curve.x, vec![0.0, 50.0, 100.0]);
        assert_eq!(curve.y, vec![100.0, 75.0, 25.0]);
    }

    // ==================== Pattern Tests ====================

    #[test]
    fn test_read_pattern_single_line() {
        let mut network = test_network(false);
        network.read_pattern("PAT1  1.0  1.2  0.8  1.1").unwrap();

        let &index = network.pattern_map.get("PAT1").unwrap();
        let pattern = &network.patterns[index];
        assert_eq!(pattern.multipliers, vec![1.0, 1.2, 0.8, 1.1]);
    }

    #[test]
    fn test_read_pattern_multiple_lines() {
        let mut network = test_network(false);
        network.read_pattern("PAT2  1.0  1.5").unwrap();
        network.read_pattern("PAT2  2.0  0.5").unwrap();

        let &index = network.pattern_map.get("PAT2").unwrap();
        let pattern = &network.patterns[index];
        assert_eq!(pattern.multipliers, vec![1.0, 1.5, 2.0, 0.5]);
    }

    // ==================== Options Tests ====================
    #[test]
    fn test_read_options_units_lps() {
        let mut network = test_network(false);
        network.read_options("UNITS  LPS").unwrap();

        assert_eq!(network.options.flow_units, FlowUnits::LPS);
        assert_eq!(network.options.unit_system, UnitSystem::SI);
        assert_eq!(network.options.pressure_units, PressureUnits::METERS);
    }

    #[test]
    fn test_read_options_units_si() {
        let mut network = test_network(false);
        network.read_options("UNITS SI").unwrap();
        assert_eq!(network.options.flow_units, FlowUnits::LPS);
        assert_eq!(network.options.unit_system, UnitSystem::SI);
        assert_eq!(network.options.pressure_units, PressureUnits::METERS);
    }

    #[test]
    fn test_read_options_units_cfs() {
        let mut network = test_network(false);
        network.read_options("UNITS  CFS").unwrap();

        assert_eq!(network.options.flow_units, FlowUnits::CFS);
        assert_eq!(network.options.unit_system, UnitSystem::US);
        assert_eq!(network.options.pressure_units, PressureUnits::PSI);
    }

    #[test]
    fn test_read_options_headloss() {
        let mut network = test_network(false);
        network.read_options("HEADLOSS  D-W").unwrap();

        assert_eq!(
            network.options.headloss_formula,
            HeadlossFormula::DarcyWeisbach
        );
    }

    #[test]
    fn test_read_options_emitter_exponent() {
        let mut network = test_network(false);
        network.read_options("EMITTER EXPONENT  0.2").unwrap();

        assert_eq!(network.options.emitter_exponent, 1.0 / 0.2);
    }

    #[test]
    fn test_read_options_trials() {
        let mut network = test_network(false);
        network.read_options("TRIALS  100").unwrap();

        assert_eq!(network.options.max_trials, 100);
    }

    #[test]
    fn test_read_options_accuracy() {
        let mut network = test_network(false);
        network.read_options("ACCURACY  0.0001").unwrap();

        assert!((network.options.accuracy - 0.0001).abs() < 1e-10);
    }

    #[test]
    fn test_read_options_minimum_pressure() {
        let mut network = test_network(false);
        network.read_options("MINIMUM PRESSURE  20").unwrap();

        assert_eq!(network.options.minimum_pressure, 20.0);
    }
    #[test]
    fn test_read_options_required_pressure() {
        let mut network = test_network(false);
        network.read_options("REQUIRED PRESSURE  30").unwrap();

        assert_eq!(network.options.required_pressure, 30.0);
    }
    #[test]
    fn test_read_options_pressure_exponent() {
        let mut network = test_network(false);
        network.read_options("PRESSURE EXPONENT  0.6").unwrap();

        assert_eq!(network.options.pressure_exponent, 0.6);
    }
    #[test]
    fn test_read_options_demand_model_pda() {
        let mut network = test_network(false);
        network.read_options("DEMAND MODEL  PDA").unwrap();

        assert_eq!(network.options.demand_model, DemandModel::PDA);
    }

    // ==================== Times Tests ====================

    #[test]
    fn test_read_times_duration_hours() {
        let mut network = test_network(false);
        network.read_times("DURATION  24  HOURS").unwrap();

        assert_eq!(network.options.time_options.duration, 24 * 3600);

        // edge case where duration is a float (net2-cl2.inp)
        network
            .read_times("  Duration           55.00 hours")
            .unwrap();
        assert_eq!(network.options.time_options.duration, 55 * 3600);
    }

    #[test]
    fn test_read_times_duration_colon_format() {
        let mut network = test_network(false);
        network.read_times("DURATION  12:30").unwrap();

        assert_eq!(network.options.time_options.duration, 12 * 3600 + 30 * 60);
    }

    #[test]
    fn test_read_times_hydraulic_timestep() {
        let mut network = test_network(false);
        network.read_times("HYDRAULIC TIMESTEP  1:00").unwrap();

        assert_eq!(network.options.time_options.hydraulic_timestep, 3600);
    }

    #[test]
    fn test_read_times_pattern_timestep() {
        let mut network = test_network(false);
        network.read_times("PATTERN TIMESTEP  2  HOURS").unwrap();

        assert_eq!(network.options.time_options.pattern_timestep, 2 * 3600);
    }

    #[test]
    fn test_read_times_start_clocktime_am() {
        let mut network = test_network(false);
        network.read_times("START CLOCKTIME  6  AM").unwrap();

        assert_eq!(network.options.time_options.start_clocktime, 6 * 3600);
    }

    #[test]
    fn test_read_times_start_clocktime_pm() {
        let mut network = test_network(false);
        network.read_times("START CLOCKTIME  6  PM").unwrap();

        assert_eq!(network.options.time_options.start_clocktime, 18 * 3600);
    }

    #[test]
    fn test_read_times_duration_minutes() {
        let mut network = test_network(false);
        network.read_times("DURATION  90  MINUTES").unwrap();

        assert_eq!(network.options.time_options.duration, 90 * 60);
    }

    #[test]
    fn test_read_times_duration_min() {
        let mut network = test_network(false);
        network.read_times("DURATION  30  MIN").unwrap();

        assert_eq!(network.options.time_options.duration, 30 * 60);
    }

    #[test]
    fn test_read_times_duration_seconds() {
        let mut network = test_network(false);
        network.read_times("DURATION  3600  SECONDS").unwrap();

        assert_eq!(network.options.time_options.duration, 3600);
    }

    #[test]
    fn test_read_times_duration_sec() {
        let mut network = test_network(false);
        network.read_times("DURATION  1800  SEC").unwrap();

        assert_eq!(network.options.time_options.duration, 1800);
    }

    #[test]
    fn test_read_times_duration_days() {
        let mut network = test_network(false);
        network.read_times("DURATION  2  DAYS").unwrap();

        assert_eq!(network.options.time_options.duration, 2 * 86400);
    }

    #[test]
    fn test_read_times_duration_day() {
        let mut network = test_network(false);
        network.read_times("DURATION  1  DAY").unwrap();

        assert_eq!(network.options.time_options.duration, 86400);
    }

    #[test]
    fn test_demand_rows_replace_initial_demand_only_once_per_node() {
        let mut network = test_network(true);
        let mut cleared = HashSet::new();
        for line in ["N1 2", "N2 3", "N1 4"] {
            network.read_demand(line, &mut cleared).unwrap();
        }

        for (id, expected) in [("N1", &[2.0, 4.0][..]), ("N2", &[3.0][..])] {
            let NodeType::Junction(junction) = &network.nodes[network.node_map[id]].node_type
            else {
                panic!("Expected junction");
            };
            assert!(
                junction
                    .demands
                    .iter()
                    .map(|d| d.basedemand)
                    .eq(expected.iter().copied())
            );
        }
    }

    // ==================== Emitter Tests ====================
    #[test]
    fn test_read_emitter_basic() {
        let mut network = test_network(true);
        network.read_emitter("N1  0.5").unwrap();

        // check if the emitter coefficient is set for the junction
        let node_index = network.node_map.get("N1").unwrap();
        let node = &network.nodes[*node_index];
        let NodeType::Junction(junction) = &node.node_type else {
            panic!("Expected Junction node type");
        };
        assert_eq!(junction.emitter_coefficient, 0.5);
    }

    // ==================== Control Tests ====================
    #[test]
    fn test_pressure_control_above() {
        let mut network = test_network(true);
        network
            .read_control("LINK L1 CLOSED IF NODE N1 BELOW 20")
            .unwrap();

        assert_eq!(network.controls.len(), 1);
        let control = network.controls.first().unwrap();
        assert_eq!(control.link_id, "L1".into());
        assert_eq!(control.setting, None);
        assert_eq!(control.status, Some(LinkStatus::Closed));
        let ControlCondition::LowPressure { node_index, target } = &control.condition else {
            panic!("Expected LowPressure control condition");
        };
        assert_eq!(*node_index, *network.node_map.get("N1").unwrap());
        assert_eq!(*target, 20.0);
    }
    #[test]
    fn test_pressure_control_setting() {
        let mut network = test_network(true);
        network
            .read_control("LINK L1 1.5 IF NODE N1 ABOVE 20")
            .unwrap();

        assert_eq!(network.controls.len(), 1);
        let control = network.controls.first().unwrap();
        assert_eq!(control.link_id, "L1".into());
        assert_eq!(control.setting, Some(1.5));
        assert_eq!(control.status, None);
        let ControlCondition::HighPressure { node_index, target } = &control.condition else {
            panic!("Expected HighPressure control condition");
        };
        assert_eq!(*node_index, *network.node_map.get("N1").unwrap());
        assert_eq!(*target, 20.0);
    }

    #[test]
    fn test_time_control() {
        let mut network = test_network(true);
        network.read_control("LINK L1 CLOSED IF TIME 1:15").unwrap();

        assert_eq!(network.controls.len(), 1);
        let control = network.controls.first().unwrap();
        assert_eq!(control.link_id, "L1".into());
        let ControlCondition::Time { seconds } = &control.condition else {
            panic!("Expected Time control condition");
        };
        assert_eq!(*seconds, 3600 + 15 * 60);
    }

    #[test]
    fn test_clock_time_control() {
        let mut network = test_network(false);
        network
            .read_control("LINK L1 CLOSED IF CLOCKTIME 1:15 PM")
            .unwrap();

        assert_eq!(network.controls.len(), 1);
        let control = network.controls.first().unwrap();
        assert_eq!(control.link_id, "L1".into());
        let ControlCondition::ClockTime { seconds } = &control.condition else {
            panic!("Expected ClockTime control condition");
        };
        assert_eq!(*seconds, 13 * 3600 + 15 * 60);
    }

    #[test]
    fn test_read_rules_with_clocktime_and_tank_level() {
        let mut network = test_network(true);
        network
            .add_node(network.read_tank("1 0 10 0 20 10 0").unwrap())
            .unwrap();
        network
            .add_link(Link {
                id: "335".into(),
                link_type: LinkType::Pump(Pump {
                    speed: 1.0,
                    head_curve_id: None,
                    power: 1.0,
                    head_curve: None,
                }),
                start_node: 0,
                end_node: 1,
                start_node_id: "N1".into(),
                end_node_id: "N2".into(),
                initial_status: LinkStatus::Open,
                vertices: None,
            })
            .unwrap();
        network
            .add_link(Link {
                id: "330".into(),
                link_type: LinkType::Pipe(Pipe {
                    length: 100.0,
                    diameter: 12.0,
                    roughness: 100.0,
                    check_valve: false,
                    headloss_formula: HeadlossFormula::HazenWilliams,
                    minor_loss: 0.0,
                }),
                start_node: 0,
                end_node: 1,
                start_node_id: "N1".into(),
                end_node_id: "N2".into(),
                initial_status: LinkStatus::Open,
                vertices: None,
            })
            .unwrap();

        let rule_1 = vec![
            "RULE 1".to_string(),
            "IF   TANK   1 LEVEL ABOVE 19.1".to_string(),
            "THEN PUMP 335 STATUS IS CLOSED".to_string(),
            "AND  PIPE 330 STATUS IS OPEN".to_string(),
        ];
        let rule_2 = vec![
            "RULE 2".to_string(),
            "IF   SYSTEM CLOCKTIME >= 8 AM".to_string(),
            "AND  SYSTEM CLOCKTIME < 6 PM".to_string(),
            "AND  TANK 1 LEVEL BELOW 12".to_string(),
            "THEN PUMP 335 STATUS IS OPEN".to_string(),
        ];
        let rule_3 = vec![
            "RULE 3".to_string(),
            "IF   SYSTEM CLOCKTIME >= 6 PM".to_string(),
            "OR   SYSTEM CLOCKTIME < 8 AM".to_string(),
            "AND  TANK 1 LEVEL BELOW 14".to_string(),
            "THEN PUMP 335 STATUS IS OPEN".to_string(),
        ];

        let lines: Vec<_> = rule_1
            .into_iter()
            .chain(rule_2)
            .chain(rule_3)
            .enumerate()
            .collect();
        network.read_rules(&lines).unwrap();
        let [rule_1, rule_2, rule_3] = network.rules.as_slice() else {
            panic!("Expected three rules")
        };

        assert_eq!(&*rule_1.id, "1");
        assert_eq!(rule_1.conditions.len(), 1);
        assert_eq!(rule_1.actions.len(), 2);
        match &rule_1.conditions[0].target {
            RuleConditionTarget::Tank { id, attribute } => {
                assert_eq!(&**id, "1");
                assert!(matches!(attribute, TankAttribute::Level));
            }
            _ => panic!("Expected tank level condition"),
        }
        assert!(matches!(
            &rule_1.conditions[0].comparison,
            ComparisonOperator::Gt
        ));
        assert!(matches!(
            rule_1.conditions[0].value,
            ConditionValue::Number(19.1)
        ));
        assert_eq!(rule_1.actions[0].link_id, "335".into());
        assert_eq!(rule_1.actions[0].status, Some(LinkStatus::Closed));
        assert_eq!(rule_1.actions[1].link_id, "330".into());
        assert_eq!(rule_1.actions[1].status, Some(LinkStatus::Open));

        assert_eq!(&*rule_2.id, "2");
        assert_eq!(rule_2.conditions.len(), 3);
        assert_eq!(rule_2.actions.len(), 1);
        assert!(matches!(
            &rule_2.conditions[0].comparison,
            ComparisonOperator::Ge
        ));
        assert!(matches!(
            rule_2.conditions[0].value,
            ConditionValue::Time(28800)
        ));
        assert!(matches!(
            &rule_2.conditions[1].comparison,
            ComparisonOperator::Lt
        ));
        assert!(matches!(
            rule_2.conditions[1].value,
            ConditionValue::Time(64800)
        ));
        assert!(matches!(
            &rule_2.conditions[2].comparison,
            ComparisonOperator::Lt
        ));
        assert!(matches!(
            rule_2.conditions[2].value,
            ConditionValue::Number(12.0)
        ));
        assert_eq!(rule_2.actions[0].link_id, "335".into());
        assert_eq!(rule_2.actions[0].status, Some(LinkStatus::Open));

        assert_eq!(&*rule_3.id, "3");
        assert_eq!(rule_3.conditions.len(), 3);
        assert_eq!(rule_3.actions.len(), 1);
        assert!(matches!(
            &rule_3.conditions[0].operator,
            RuleConditionOperator::And
        ));
        assert!(matches!(
            &rule_3.conditions[1].operator,
            RuleConditionOperator::Or
        ));
        assert!(matches!(
            &rule_3.conditions[2].operator,
            RuleConditionOperator::And
        ));
        assert!(matches!(
            rule_3.conditions[0].value,
            ConditionValue::Time(64800)
        ));
        assert!(matches!(
            rule_3.conditions[1].value,
            ConditionValue::Time(28800)
        ));
        assert!(matches!(
            rule_3.conditions[2].value,
            ConditionValue::Number(14.0)
        ));
        assert_eq!(rule_3.actions[0].link_id, "335".into());
        assert_eq!(rule_3.actions[0].status, Some(LinkStatus::Open));
    }

    #[test]
    fn test_read_rule_action() {
        let network = test_network(true);

        let action = network
            .read_rule_action("THEN LINK L1 STATUS IS CLOSED", true)
            .unwrap();

        assert_eq!(action.link_id, "L1".into());
        assert_eq!(action.status, Some(LinkStatus::Closed));
        assert_eq!(action.setting, None);
        assert!(action.default_active);
    }
    #[test]
    fn test_read_rule_condition_clocktime() {
        let network = test_network(true);
        let condition = network
            .read_rule_condition("IF SYSTEM CLOCKTIME >= 8 AM")
            .unwrap();
        assert_eq!(condition.operator, RuleConditionOperator::And);
        assert_eq!(
            condition.target,
            RuleConditionTarget::System {
                attribute: SystemAttribute::ClockTime
            }
        );
        assert_eq!(condition.comparison, ComparisonOperator::Ge);
        assert_eq!(condition.value, ConditionValue::Time(28800));
    }

    #[test]
    fn test_read_rule_condition_link_flow() {
        let network = test_network(true);
        let condition = network
            .read_rule_condition("IF LINK L1 FLOW ABOVE 100")
            .unwrap();
        assert_eq!(condition.operator, RuleConditionOperator::And);
        assert_eq!(
            condition.target,
            RuleConditionTarget::Link {
                id: "L1".into(),
                attribute: LinkAttribute::Flow
            }
        );
        assert_eq!(condition.comparison, ComparisonOperator::Gt);
        assert_eq!(condition.value, ConditionValue::Number(100.0));
    }

    #[test]
    fn test_read_rule_condition_link_status() {
        let network = test_network(true);
        let condition = network
            .read_rule_condition("IF LINK L1 STATUS IS OPEN")
            .unwrap();
        assert_eq!(condition.operator, RuleConditionOperator::And);
        assert_eq!(
            condition.target,
            RuleConditionTarget::Link {
                id: "L1".into(),
                attribute: LinkAttribute::Status
            }
        );
        assert_eq!(condition.comparison, ComparisonOperator::Eq);
        assert_eq!(condition.value, ConditionValue::Status(LinkStatus::Open));
    }

    #[test]
    fn test_read_rule_condition_link_setting() {
        let network = test_network(true);
        let condition = network
            .read_rule_condition("IF LINK L1 SETTING IS 1.5")
            .unwrap();
        assert_eq!(condition.operator, RuleConditionOperator::And);
        assert_eq!(
            condition.target,
            RuleConditionTarget::Link {
                id: "L1".into(),
                attribute: LinkAttribute::Setting
            }
        );
        assert_eq!(condition.comparison, ComparisonOperator::Eq);
        assert_eq!(condition.value, ConditionValue::Number(1.5));
    }
}
