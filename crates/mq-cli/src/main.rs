#![forbid(unsafe_code)]

use std::path::PathBuf;

use anyhow::Result;
use clap::{Parser, Subcommand};
use mq_cli::compare::compare_sites_files;
use mq_cli::pipeline::{dryrun_mqpar, execute_pipeline, inspect_database, RunOptions};

#[derive(Parser, Debug)]
#[command(
    name = "maxquant-rs",
    version,
    about = "100% pure-Rust high-throughput MaxQuant & Andromeda PTM discovery engine"
)]
struct Cli {
    #[command(subcommand)]
    command: Option<Commands>,

    /// Direct drop-in shorthand: `maxquant-rs <path/to/mqpar.xml>`
    #[arg(value_name = "MQPAR_XML")]
    mqpar_positional: Option<PathBuf>,
}

#[derive(Subcommand, Debug)]
enum Commands {
    /// Execute full MaxQuant-RS identification, PTM site localization, FDR, and quantification pipeline
    Run {
        mqpar: PathBuf,
        #[arg(short, long)]
        threads: Option<usize>,
        #[arg(long)]
        modifications_xml: Option<PathBuf>,
        #[arg(long)]
        thermo_parser: Option<PathBuf>,
        #[arg(short, long)]
        output_dir: Option<PathBuf>,
        #[arg(long)]
        brute_force_verify: bool,
        #[arg(long)]
        diagnostics_dir: Option<PathBuf>,
    },
    /// Validate `mqpar.xml` and print planned execution stages
    Dryrun { mqpar: PathBuf },
    /// Build in-memory FASTA + PTM `DatabaseIndex` and print JSON diagnostics
    InspectDb {
        mqpar: PathBuf,
        #[arg(long)]
        modifications_xml: Option<PathBuf>,
    },
    /// Differential site-level parity comparator between two MaxQuant `*Sites.txt` tables
    CompareSites {
        our_sites: PathBuf,
        ref_sites: PathBuf,
        #[arg(long)]
        json: Option<PathBuf>,
    },
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Some(Commands::Run {
            mqpar,
            threads,
            modifications_xml,
            thermo_parser,
            output_dir,
            brute_force_verify,
            diagnostics_dir,
        }) => {
            let summary = execute_pipeline(&RunOptions {
                mqpar_path: mqpar,
                threads_override: threads,
                modifications_xml,
                thermo_parser,
                output_dir_override: output_dir,
                brute_force_verify,
                diagnostics_dir,
            })?;
            println!("{}", serde_json::to_string_pretty(&summary)?);
        }
        Some(Commands::Dryrun { mqpar }) => {
            let text = dryrun_mqpar(&mqpar)?;
            println!("{text}");
        }
        Some(Commands::InspectDb {
            mqpar,
            modifications_xml,
        }) => {
            let report = inspect_database(&mqpar, modifications_xml.as_deref())?;
            println!("{}", serde_json::to_string_pretty(&report)?);
        }
        Some(Commands::CompareSites {
            our_sites,
            ref_sites,
            json,
        }) => {
            let rep = compare_sites_files(&our_sites, &ref_sites)?;
            let pretty = serde_json::to_string_pretty(&rep)?;
            if let Some(out_json) = json {
                std::fs::write(&out_json, &pretty)?;
            }
            println!("{pretty}");
        }
        None => {
            if let Some(mqpar) = cli.mqpar_positional {
                let summary = execute_pipeline(&RunOptions {
                    mqpar_path: mqpar,
                    ..RunOptions::default()
                })?;
                println!("{}", serde_json::to_string_pretty(&summary)?);
            } else {
                anyhow::bail!("Provide a subcommand (`run`, `dryrun`, `inspect-db`, `compare-sites`) or `<mqpar.xml>` path");
            }
        }
    }
    Ok(())
}
