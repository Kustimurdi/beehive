using Pkg
Pkg.activate("./env_qg_vector/")

# Load packages directly (they should be available via JULIA_PROJECT)
using DataFrames
using CSV
using ArgParse
using JSON3
using Random
using Dates

# Load our modules
include("src/interaction_kernels.jl")
include("src/definitions.jl")
include("src/methods.jl")
include("src/save_data.jl")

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
        "--run-folder-name", "-n"
            help = "Base name for output folder"
            arg_type = String
            default = "simulation"
        "--timestamp"
            help = "Add timestamp to output files"
            action = :store_true
        "--replicate", "-r"
            help = "Replicate number (for batch runs)"
            arg_type = Int
        "--seed", "-s"
            help = "Random seed for reproducibility (auto-generated if not specified)"
            arg_type = Int
        "--verbose", "-v"
            help = "Verbose output"
            action = :store_true
        "--save-results"
            help = "Whether to save results (states and summary) to files"
            action = :store_true
        "--save-all"
            help = "Whether to save all results to files"
            action = :store_true
        # Direct parameter specification (overrides config file)
        "--n-bees"
            help = "Number of bees"
            arg_type = Int
        "--n-tasks"
            help = "Number of tasks"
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
        "--prefactor-type"
            help = "Interaction kernel prefactor type (e.g., standard_prefactor, vector_product, ratios_product)"
            arg_type = String
        "--heaviside-arg-type"
            help = "Interaction kernel Heaviside argument type (e.g., difference, ratio, subtraction_of_rest, onesided_subtraction_of_rest)"
            arg_type = String
        # Initial conditions
        "--random-init"
            help = "Use random initial conditions"
            arg_type = Bool
            nargs = '?'
        "--init-task-range"
            help = "Range for initial tasks values (min,max)"
            arg_type = Int
            nargs = 2
        "--init-suppression-prob"
            help = "Probability of initial suppression being true"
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
        "n_bees" => 5,
        "n_tasks" => 2,
        "max_simulation_time" => 3.0,
        "production_rate" => 500,
        "degeneration_rate" => 1,
        "interaction_rate" => 10,
        "lambda_sensitivity" => 10.0,
        "time_period_suppression" => 1.0,
        "resolve_suppression_rate" => 10000000.0,
        "record_history_interval" => 1.0,
        "random_init" => true,
        "init_tasks_range" => [250, 250],
        "init_suppression_prob" => 0.0,
        "interaction_kernel_prefactor_type" => "standard_prefactor",
        "interaction_kernel_heaviside_arg_type" => "difference",
        "seed" => nothing  # Will be auto-generated if not specified
    )
end

function merge_config_with_args(config::Dict, args::Dict)
    """Merge configuration with command line arguments (args override config)"""
    merged = copy(config)
    
    # Map command line arguments to config keys
    arg_mapping = Dict(
        "n-bees" => "n_bees",
        "n-tasks" => "n_tasks",
        "seed" => "seed",
        "max-time" => "max_simulation_time",
        "production-rate" => "production_rate",
        "degeneration-rate" => "degeneration_rate",
        "interaction-rate" => "interaction_rate",
        "lambda-sensitivity" => "lambda_sensitivity",
        "time-period-suppression" => "time_period_suppression",
        "resolve-suppression-rate" => "resolve_suppression_rate",
        "record-interval" => "record_history_interval",
        "random-init" => "random_init",
        "init-suppression-prob" => "init_suppression_prob",
        "init-tasks-range" => "init_tasks_range",
        "prefactor-type" => "interaction_kernel_prefactor_type",
        "heaviside-arg-type" => "interaction_kernel_heaviside_arg_type",
        "replicate" => "replicate"
    )
    
    for (arg_key, config_key) in arg_mapping
        if haskey(args, arg_key) && (args[arg_key] !== nothing)
            merged[config_key] = args[arg_key]
        end
    end
    
    return merged
end

function initialize_hive_from_config(config::Dict)
    """Initialize hive from configuration dictionary"""
    hive_config = nHiveConfig(
        config["production_rate"],
        config["degeneration_rate"],
        config["interaction_rate"],
        config["lambda_sensitivity"],
        config["time_period_suppression"],
        config["resolve_suppression_rate"],
        config["n_bees"],
        config["max_simulation_time"],
        config["n_tasks"],
        Symbol(config["interaction_kernel_prefactor_type"]),
        Symbol(config["interaction_kernel_heaviside_arg_type"]);
        record_history_interval = config["record_history_interval"]
    )
    
    hive = nHive(hive_config)
    
    # Set initial conditions
    if config["random_init"]
        println("Random initialization of hive state...")
        n_min, n_max = config["init_tasks_range"]
        hive.current_task_values .= rand(n_min:n_max, config["n_bees"], config["n_tasks"])
        hive.current_suppression_values .= rand(config["n_bees"]) .< config["init_suppression_prob"]
    end

    return hive
end

function run_single_simulation(config::Dict, output_dir::String, run_folder_name::String; 
                              timestamp::Bool=false, verbose::Bool=true, save_results=false, save_all=false)
    """Run a single simulation with given configuration"""
    
    # Make a copy to avoid modifying the original config
    config = copy(config)
    
    timepoint = now()
    config["run_timestamp"] = string(timepoint)
    config["replicate"] = get(config, "replicate", 1)
    replicate = config["replicate"]
    
    # Handle random seed
    if get(config, "seed", nothing) === nothing
        # Generate a seed based on replicate number and current time
        seed_value = abs(hash((replicate, time_ns()))) % Int32
        config["seed"] = Int(seed_value)
    else
        seed_value = Int(config["seed"])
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
    
    println("Starting simulation...")
    # Run simulation
    start_time = time()
    results = run_gillespie_simulation!(hive, verbose=verbose)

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

    foldername = "$(run_folder_name)_rep$(replicate)"

    if timestamp
        time_str = Dates.format(timepoint, "yyyy-mm-dd_HHMMSS")
        foldername *= "_$time_str"
    end

    run_output_dir = joinpath(output_dir, foldername)
    
    if save_all
        save_simulation_results(results, run_output_dir;
                                save_states=true,
                                save_summary=true,
                                save_events=true,
                                save_suppression=true)
    else        
        save_simulation_results(results, run_output_dir;
                                save_states=true,
                                save_summary=false,
                                save_events=true,
                                save_suppression=false)
    end

    # Save configuration and metadata
    save_metadata_to_config(config, run_output_dir)

    return results
end

function main()

    """Main function for command line usage"""
    args = parse_commandline()
    if !isempty(args["config"])
        config = load_config_from_json(args["config"])
    else
        config = create_default_config()
    end
    
    # Merge with command line arguments
    config = merge_config_with_args(config, args)

    println("Running simulation with the following configuration:")
    for (key, value) in config
        println("  $key: $value")
    end
    println()

    # Run simulation
    results = run_single_simulation(
        config,
        args["output-dir"],
        args["run-folder-name"];
        timestamp=args["timestamp"],
        verbose=args["verbose"],
        save_results=args["save-results"],
        save_all=args["save-all"]
    )
    
    println("Simulation completed successfully!")
    return results
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end