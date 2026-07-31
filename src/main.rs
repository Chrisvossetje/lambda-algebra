use std::time::Instant;

use lambda_algebra::{format_table, write_outputs, CurtisComputation, MAX_DEGREE};

fn main() {
    let mut args = std::env::args().skip(1);
    let Some(bound) = args.next() else {
        eprintln!("usage: lambda-algebra <bound> [--degree]");
        std::process::exit(2);
    };
    let bound = bound.parse::<u32>().unwrap_or_else(|_| {
        eprintln!("bound must be a nonnegative integer");
        std::process::exit(2);
    });
    let degree_mode = match args.next().as_deref() {
        None => false,
        Some("--degree") => true,
        Some(other) => {
            eprintln!("unknown option: {other}");
            std::process::exit(2);
        }
    };
    if args.next().is_some() {
        eprintln!("too many arguments");
        std::process::exit(2);
    }
    if degree_mode && bound >= MAX_DEGREE {
        eprintln!("degree must be at most {MAX_DEGREE}");
        std::process::exit(2);
    }
    if !degree_mode && bound >= MAX_DEGREE {
        eprintln!("stem must be at most {MAX_DEGREE}");
        std::process::exit(2);
    }

    let start = Instant::now();
    let computation = if degree_mode {
        CurtisComputation::through_degree(bound)
    } else {
        CurtisComputation::through_stem(bound)
    };
    println!("Computing basis took: {:?}", start.elapsed());

    let mult = Instant::now();
    let products =
        computation.unstable_multiplication_table(bound, (!degree_mode).then_some(bound));
    println!("Computing multiplication took: {:?}", mult.elapsed());

    write_outputs(&format_table(computation.table()), &products).unwrap_or_else(|error| {
        eprintln!("could not write output files: {error}");
        std::process::exit(1);
    });
    println!(
        "Wrote basis.txt and multiplication/sphere-*.tsv\nProgram took: {:?}",
        start.elapsed()
    );
}
