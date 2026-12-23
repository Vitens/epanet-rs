//! Time one fresh simulation. A separate, untimed run can export the f64
//! report arrays to compare results without serialization in the benchmark.
use epanet_rs::simulation::Simulation;
use std::io::{BufWriter, Write};
use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let input = args.next().ok_or("expected an INP file")?;
    let mut parallel = false;
    // Historical commits predate the optional ordered worker API.
    #[cfg(ordered)]
    let mut workers = None;
    let mut repeats: usize = 1;
    let mut all_steps = false;
    let mut dump = None;
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--parallel" => parallel = true,
            "--all-steps" => all_steps = true,
            "--repeat" => repeats = args.next().ok_or("missing repeat count")?.parse()?,
            #[cfg(ordered)]
            "--ordered-threads" => {
                workers = Some(args.next().ok_or("missing worker count")?.parse()?)
            }
            "--dump" => dump = Some(args.next().ok_or("missing dump path")?),
            _ => return Err(format!("unknown argument {arg}").into()),
        }
    }

    if repeats == 0 || (repeats > 1 && dump.is_some()) {
        return Err("expected positive repeats and a single run when dumping".into());
    }
    for _ in 0..repeats {
        run(
            &input,
            parallel,
            all_steps,
            dump.as_deref(),
            #[cfg(ordered)]
            workers,
        )?;
    }
    Ok(())
}

fn run(
    input: &str,
    parallel: bool,
    all_steps: bool,
    dump: Option<&str>,
    #[cfg(ordered)] workers: Option<usize>,
) -> Result<(), Box<dyn std::error::Error>> {
    let start = Instant::now();
    let mut simulation = Simulation::from_file(input)?;
    let loaded = Instant::now();
    if all_steps {
        simulation.skip_timesteps = false;
    }
    simulation.initialize_hydraulics()?;
    let initialized = Instant::now();
    #[cfg(not(ordered))]
    let result = simulation.solve_hydraulics(parallel)?;
    #[cfg(ordered)]
    let result = match workers {
        Some(n) => simulation.solve_hydraulics_ordered(n)?,
        None => simulation.solve_hydraulics(parallel)?,
    };
    let finished = Instant::now();
    std::hint::black_box(&result);

    let times = &simulation.network.options.time_options;
    let n = simulation.network.nodes.len();
    let m = simulation.network.links.len();
    let reports = times.duration / times.report_timestep + 1;
    for (rows, width) in [(&result.heads, n), (&result.flows, m), (&result.demands, n)] {
        assert_eq!(rows.len(), reports);
        assert!(rows.iter().all(|row| row.len() == width));
    }
    println!(
        "{} {} {} {n} {m} {reports}",
        (loaded - start).as_nanos(),
        (initialized - loaded).as_nanos(),
        (finished - initialized).as_nanos()
    );
    if let Some(path) = dump {
        let mut writer = BufWriter::with_capacity(1024 * 1024, std::fs::File::create(path)?);
        for rows in [&result.heads, &result.flows, &result.demands] {
            for x in rows.iter().flatten() {
                writer.write_all(&x.to_ne_bytes())?;
            }
        }
        writer.flush()?;
    }
    Ok(())
}
