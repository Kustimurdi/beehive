#!/usr/bin/env julia

"""
This script currently skips the environment activation and runs the simulation directly.
"""

#using Pkg
#Pkg.activate("./env_qg_vector/")

# Load packages directly (they should be available via JULIA_PROJECT)
using DataFrames
using CSV
using ArgParse
using JSON3
using Random
using Dates

# Load our modules
include("src/compact_def.jl")
include("src/methods.jl")


#global const used_prefactor_type = :ratios_product
global const used_prefactor_type = :standard_prefactor
global const used_heaviside_arg_type = :subtracting_ratios


function parse_commandline()
    s = ArgParseSettings(description = "Run Gillespie bee simulations with flexible configuration")
    
    @add_arg_table! s begin
        "--config", "-c"
            help = "JSON configuration file path"
            arg_type = String
            default = ""
        "--output-dir", "-o"
            help = "Output directory for results"
            arg_type = String
            default = "results/"
        "--base-name", "-n"
            help = "Base name for output files"
            arg_type = String
            default = "simulation"
        "--timestamp"
            help = "Add timestamp to output files"
            action = :store_true
        "--replicate", "-r"
            help = "Replicate number (for batch runs)"
            arg_type = Int
            default = 1
        "--seed", "-s"
            help = "Random seed for reproducibility (auto-generated if not specified)"
            arg_type = Int
        "--verbose", "-v"
            help = "Verbose output"
            action = :store_true
        # Direct parameter specification (overrides config file)
        "--n-bees"
            help = "Number of bees"
            arg_type = Int
        "--max-time"
            help = "Maximum simulation time"
            arg_type = Float64
        "--production-rate"
            help = "Production rate"
            arg_type = Float64
        "--degeneration-rate"
            help = "Degeneration rate"
            arg_type = Float64
        "--interaction-rate"
            help = "Interaction rate"
            arg_type = Float64
        "--lambda-sensitivity"
            help = "Lambda sensitivity parameter"
            arg_type = Float64
        "--time-period-suppression"
            help = "Time period for suppression"
            arg_type = Float64
        "--resolve-suppression-rate"
            help = "Rate of suppression resolution"
            arg_type = Float64
        "--record-interval"
            help = "History recording interval"
            arg_type = Float64
        # Initial conditions
        "--random-init"
            help = "Use random initial conditions"
            arg_type = Bool
            nargs = '?'
            default = nothing
        "--init-n1-range"
            help = "Range for initial n1 values (min,max)"
            arg_type = Int
            nargs = 2
            default = nothing
        "--init-n2-range"
            help = "Range for initial n2 values (min,max)"
            arg_type = Int
            nargs = 2
            default = nothing
        "--init-q1-prob"
            help = "Probability of initial q1 being true"
            arg_type = Float64
        "--init-q2-prob"
            help = "Probability of initial q2 being true"
            arg_type = Float64
    end
    
    return parse_args(s)
end

function load_config_from_json(config_path::String)
    """Load simulation configuration from JSON file"""
    if !isfile(config_path)
        error("Configuration file not found: $config_path")
    end
    
    config_data = JSON3.read(read(config_path, String))
    # Convert JSON3.Object to Dict with string keys
    return Dict(String(k) => v for (k, v) in config_data)
end

function create_default_config()
    """Create default configuration dictionary"""
    return Dict(
        "n_bees" => 10,
        "max_simulation_time" => 100.0,
        "production_rate" => 0.5,
        "degeneration_rate" => 0.3,
        "interaction_rate" => 0.01,
        "lambda_sensitivity" => 2.0,
        "time_period_suppression" => 5.0,
        "resolve_suppression_rate" => 0.2,
        "record_history_interval" => 1.0,
        "random_init" => true,
        "init_n1_range" => [10, 10],
        "init_n2_range" => [10, 10],
        "init_q1_prob" => 0.5,
        "init_q2_prob" => 0.5,
        "seed" => nothing  # Will be auto-generated if not specified
    )
end

function merge_config_with_args(config::Dict, args::Dict)
    """Merge configuration with command line arguments (args override config)"""
    merged = copy(config)
    
    # Map command line arguments to config keys
    arg_mapping = Dict(
        "n-bees" => "n_bees",
        "max-time" => "max_simulation_time",
        "production-rate" => "production_rate",
        "degeneration-rate" => "degeneration_rate",
        "interaction-rate" => "interaction_rate",
        "lambda-sensitivity" => "lambda_sensitivity",
        "time-period-suppression" => "time_period_suppression",
        "resolve-suppression-rate" => "resolve_suppression_rate",
        "record-interval" => "record_history_interval",
        "random-init" => "random_init",
        "init-q1-prob" => "init_q1_prob",
        "init-q2-prob" => "init_q2_prob",
        "init-n1-range" => "init_n1_range",
        "init-n2-range" => "init_n2_range"
    )
    
    for (arg_key, config_key) in arg_mapping
        if (args[arg_key] !== nothing) && !isempty(args[arg_key])
            merged[config_key] = args[arg_key]
        end
    end
    
    # Handle seed argument
    if args["seed"] !== nothing
        merged["seed"] = args["seed"]
    end
   
    return merged
end

function initialize_hive_from_config(config::Dict)
    """Initialize hive from configuration dictionary"""
    hive_config = HiveConfig(
        config["production_rate"],
        config["degeneration_rate"],
        config["interaction_rate"],
        config["lambda_sensitivity"],
        config["time_period_suppression"],
        config["resolve_suppression_rate"],
        config["n_bees"],
        config["max_simulation_time"];
        record_history_interval = config["record_history_interval"]
    )

    println("Creating hive with configuration:")
    for (key, value) in config
        println("  $key: $value")
    end
    println()
    
    hive = Hive(hive_config)
    
    println("current hive state initialized with zeros.")
    println(hive)
    
    println("check if random initialization is requested...")
    println("random_init: ", config["random_init"])
    println()

    # Set initial conditions
    if config["random_init"]
        println("Random initialization of hive state...")
        n1_min, n1_max = config["init_n1_range"]
        n2_min, n2_max = config["init_n2_range"]
        println("Initializing hive with random conditions:")
        println("  n1 range: [$n1_min, $n1_max]")
        println("  n2 range: [$n2_min, $n2_max]")
        println("  q1 probability: $(config["init_q1_prob"])")
        println("  q2 probability: $(config["init_q2_prob"])")
        
        for i in 1:config["n_bees"]
            hive.current_bees_n1[i] = rand(n1_min:n1_max)
            hive.current_bees_n2[i] = rand(n2_min:n2_max)
            hive.current_bees_q1[i] = rand() < config["init_q1_prob"]
            hive.current_bees_q2[i] = rand() < config["init_q2_prob"]
        end
    end
    
    println("Initial hive state after random initialization:")
    println(hive)
    println()
    return hive
end

function run_single_simulation(config::Dict, output_dir::String, base_name::String; 
                              timestamp::Bool=false, replicate::Int=1, verbose::Bool=false, save_results=true)
    """Run a single simulation with given configuration"""
    
    # Handle random seed
    if config["seed"] === nothing
        # Generate a seed based on replicate number and current time
        seed_value = abs(hash((replicate, time_ns()))) % UInt32
        config = copy(config)  # Don't modify the original
        config["seed"] = Int(seed_value)
    else
        seed_value = UInt32(config["seed"])
    end
    
    # Set the random seed for reproducibility
    Random.seed!(seed_value)
    
    if verbose
        println("Starting simulation with configuration:")
        for (key, value) in config
            println("  $key: $value")
        end
        println("Random seed: $(seed_value)")
        println()
    end
    
    # Initialize hive
    hive = initialize_hive_from_config(config)
    
    if verbose
        println("Initial hive state:")
        for i in 1:config["n_bees"]
            println("  Bee $i: n1=$(hive.current_bees_n1[i]), n2=$(hive.current_bees_n2[i]), q1=$(hive.current_bees_q1[i]), q2=$(hive.current_bees_q2[i])")
        end
        println()
    end
    
    # Run simulation
    start_time = time()
    results = run_gillespie!(hive, verbose)

    end_time = time()
    
    if verbose
        println("Simulation completed:")
        println("  Final time: $(results.final_time)")
        println("  Total events: $(results.total_events)")
        println("  Wall time: $(round(end_time - start_time, digits=2)) seconds")
        println()
    end
    
    if !save_results
        return results
    end

    # Generate foldername
    foldername = base_name
    if replicate > 1
        foldername = "$(filename)_rep_$(replicate)"
    end
    if timestamp
        foldername = "$(foldername)_$(Dates.format(Dates.now(), "yyyy-mm-dd_HHMMSS"))"
    end

    output_dir = joinpath(output_dir, foldername)

    basic_naming_convention = true

    # Save results
    save_results_to_csv(results, foldername,
                       output_dir=output_dir,
                       timestamp=timestamp,
                       create_dir=true,
                       basic_naming_convention=basic_naming_convention) # Use basic naming convention to avoid overly long paths
    
    # Save configuration for reproducibility
    config_path = joinpath(output_dir, "$(foldername)_config.json")
    if basic_naming_convention
        config_path = joinpath(output_dir, "config.json")
    end
    open(config_path, "w") do io
        JSON3.pretty(io, config)
    end
    
    if verbose
        println("Configuration saved to: $config_path")
    end
    
    return results
end

function main()
    println("used prefactor: $(used_prefactor_type)")
    println("used heaviside: $(used_heaviside_arg_type)")
    """Main function for command line usage"""
    args = parse_commandline()
    
    #println("Parsed command line arguments:")
    #for (key, value) in args
    #    println("  $key: $value")
    #end
    #println()
    # Load or create configuration
    if !isempty(args["config"])
        config = load_config_from_json(args["config"])
    #    println("Loaded configuration from file: ", args["config"])
    #    println("config keys and values:")
    #    for (key, value) in config
    #        println("  $key: $value")
    #    end
    #    println()
    else
        config = create_default_config()
    #    println("Using default configuration.")
    #    println("config keys and values:")
    #    for (key, value) in config
    #        println("  $key: $value")
    #    end
    end
    
    # Merge with command line arguments
    config = merge_config_with_args(config, args)
    #println("Final configuration after merging with command line arguments:")
    #for (key, value) in config
    #    println("  $key: $value")
    #end
    #println()

    # Run simulation
    results = run_single_simulation(
        config,
        args["output-dir"],
        args["base-name"];
        timestamp=args["timestamp"],
        replicate=args["replicate"],
        verbose=args["verbose"]
    )
    
    println("Simulation completed successfully!")
    return results
end

# Export functions for use in other scripts
export run_single_simulation, load_config_from_json, create_default_config

# Run main if this file is executed directly
if abspath(PROGRAM_FILE) == @__FILE__
    println("ich runne jz main")
    main()
end
