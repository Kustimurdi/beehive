"""
Test suite for multi-task hive simulation structs.

This file tests the new nHiveConfig, nHive, nSimulationResults, and nHiveConfigParams
structs to ensure they work correctly with flexible numbers of tasks/queen genes.

Usage: julia test_structs.jl
"""

# Include the struct definitions
include("src/compact_def.jl")

using Test

# Test counters
passed_tests = 0
total_tests = 0

function increment_total_tests()
    global total_tests += 1
end

function increment_passed_tests()
    global passed_tests += 1
end

macro test_with_counter(ex)
    quote
        increment_total_tests()
        try
            @test $(esc(ex))
            increment_passed_tests()
            println("  ✓ Test passed")
        catch e
            println("  ✗ Test failed: $e")
            rethrow(e)
        end
    end
end

"""
Test basic construction of all structs with valid parameters.
"""
function test_basic_construction()
    println("\n=== Testing Basic Construction ===")
    
    println("Testing nHiveConfigParams with defaults...")
    @test_with_counter begin
        params = nHiveConfigParams()
        params isa nHiveConfigParams
    end
    
    println("Testing nHiveConfigParams with custom values...")
    @test_with_counter begin
        custom_params = nHiveConfigParams(n_bees=20, n_tasks=3, production_rate=0.2)
        custom_params.n_bees == 20 && custom_params.n_tasks == 3 && custom_params.production_rate == 0.2
    end
    
    println("Testing conversion to nHiveConfig...")
    @test_with_counter begin
        params = nHiveConfigParams(n_bees=5, n_tasks=2)
        config = create_nhive_config(params)
        config isa nHiveConfig && config.n_bees == 5 && config.n_tasks == 2
    end
    
    println("Testing nHive creation...")
    @test_with_counter begin
        config = create_nhive_config(nHiveConfigParams(n_bees=3, n_tasks=2))
        hive = nHive(config)
        hive isa nHive
    end
    
    println("Testing nSimulationResults creation...")
    @test_with_counter begin
        config = create_nhive_config(nHiveConfigParams(n_bees=3, n_tasks=2))
        results = nSimulationResults(config)
        results isa nSimulationResults
    end
    
    println("✅ Basic construction tests completed")
end

"""
Test that validation catches invalid inputs and throws appropriate errors.
"""
function test_validation()
    println("\n=== Testing Validation ===")
    
    println("Testing negative production_rate...")
    @test_with_counter begin
        try
            nHiveConfigParams(production_rate=-0.1)
            false  # Should not reach here
        catch ArgumentError
            true
        end
    end
    
    println("Testing negative degeneration_rate...")
    @test_with_counter begin
        try
            nHiveConfigParams(degeneration_rate=-0.05)
            false
        catch ArgumentError
            true
        end
    end
    
    println("Testing zero n_bees...")
    @test_with_counter begin
        try
            nHiveConfigParams(n_bees=0)
            false
        catch ArgumentError
            true
        end
    end
    
    println("Testing zero n_tasks...")
    @test_with_counter begin
        try
            nHiveConfigParams(n_tasks=0)
            false
        catch ArgumentError
            true
        end
    end
    
    println("Testing negative lambda_sensitivity...")
    @test_with_counter begin
        try
            nHiveConfigParams(lambda_sensitivity=-1.0)
            false
        catch ArgumentError
            true
        end
    end
    
    println("Testing unreasonably large n_bees...")
    @test_with_counter begin
        try
            nHiveConfigParams(n_bees=50000)
            false
        catch ArgumentError
            true
        end
    end
    
    println("Testing invalid recording interval...")
    @test_with_counter begin
        try
            nHiveConfigParams(max_simulation_time=10.0, record_history_interval=20.0)
            false
        catch ArgumentError
            true
        end
    end
    
    println("Testing zero simulation time...")
    @test_with_counter begin
        try
            nHiveConfigParams(max_simulation_time=0.0)
            false
        catch ArgumentError
            true
        end
    end
    
    println("✅ Validation tests completed")
end

"""
Test that arrays have correct dimensions for different configurations.
"""
function test_array_dimensions()
    println("\n=== Testing Array Dimensions ===")
    
    # Test parameters
    n_bees = 5
    n_tasks = 3
    max_time = 10.0
    record_interval = 1.0
    
    params = nHiveConfigParams(
        n_bees=n_bees,
        n_tasks=n_tasks,
        max_simulation_time=max_time,
        record_history_interval=record_interval
    )
    config = create_nhive_config(params)
    
    println("Testing nHive array dimensions...")
    hive = nHive(config)
    
    @test_with_counter size(hive.current_task_values) == (n_bees, n_tasks)
    @test_with_counter size(hive.current_suppression_values) == (n_bees, n_tasks)
    @test_with_counter size(hive.suppression_starting_times) == (n_bees, n_tasks)
    @test_with_counter size(hive.current_epoch_production_count) == (n_bees, n_tasks)
    @test_with_counter size(hive.current_epoch_degeneration_count) == (n_bees, n_tasks)
    @test_with_counter size(hive.current_epoch_suppression_count) == (n_bees, n_tasks)
    @test_with_counter size(hive.current_epoch_resolution_count) == (n_bees, n_tasks)
    
    println("Testing nSimulationResults array dimensions...")
    results = nSimulationResults(config)
    expected_history_size = ceil(Int, max_time / record_interval) + 1
    
    @test_with_counter size(results.bees_tasks_history) == (n_bees, n_tasks, expected_history_size)
    @test_with_counter size(results.bees_suppression_history) == (n_bees, n_tasks, expected_history_size)
    @test_with_counter size(results.production_count_history) == (n_bees, n_tasks, expected_history_size)
    @test_with_counter size(results.degeneration_count_history) == (n_bees, n_tasks, expected_history_size)
    @test_with_counter size(results.suppression_count_history) == (n_bees, n_tasks, expected_history_size)
    @test_with_counter size(results.resolution_count_history) == (n_bees, n_tasks, expected_history_size)
    @test_with_counter length(results.total_production_events) == n_tasks
    @test_with_counter length(results.total_degeneration_events) == n_tasks
    @test_with_counter length(results.total_suppression_events) == n_tasks
    @test_with_counter length(results.total_resolution_events) == n_tasks
    
    println("✅ Array dimension tests completed")
end

"""
Test flexibility with different numbers of tasks.
"""
function test_task_flexibility()
    println("\n=== Testing Task Number Flexibility ===")
    
    task_numbers = [1, 2, 5, 10, 50]
    n_bees = 10
    
    for n_tasks in task_numbers
        println("Testing with n_tasks=$n_tasks...")
        
        @test_with_counter begin
            params = nHiveConfigParams(n_bees=n_bees, n_tasks=n_tasks)
            config = create_nhive_config(params)
            hive = nHive(config)
            results = nSimulationResults(config)
            
            # Check nHive arrays
            size(hive.current_task_values, 2) == n_tasks &&
            size(hive.current_suppression_values, 2) == n_tasks &&
            size(hive.current_epoch_production_count, 2) == n_tasks
        end
        
        @test_with_counter begin
            params = nHiveConfigParams(n_bees=n_bees, n_tasks=n_tasks)
            config = create_nhive_config(params)
            results = nSimulationResults(config)
            
            # Check nSimulationResults arrays
            size(results.bees_tasks_history, 2) == n_tasks &&
            length(results.total_production_events) == n_tasks &&
            length(results.total_degeneration_events) == n_tasks
        end
    end
    
    println("✅ Task flexibility tests completed")
end

"""
Test different numbers of bees.
"""
function test_bee_flexibility()
    println("\n=== Testing Bee Number Flexibility ===")
    
    bee_numbers = [1, 5, 10, 100, 1000]
    n_tasks = 5
    
    for n_bees in bee_numbers
        println("Testing with n_bees=$n_bees...")
        
        @test_with_counter begin
            params = nHiveConfigParams(n_bees=n_bees, n_tasks=n_tasks)
            config = create_nhive_config(params)
            hive = nHive(config)
            results = nSimulationResults(config)
            
            # Check dimensions
            size(hive.current_task_values, 1) == n_bees &&
            size(results.bees_tasks_history, 1) == n_bees
        end
    end
    
    println("✅ Bee flexibility tests completed")
end

"""
Test initial values and state.
"""
function test_initial_state()
    println("\n=== Testing Initial State ===")
    
    params = nHiveConfigParams(n_bees=3, n_tasks=2)
    config = create_nhive_config(params)
    hive = nHive(config)
    results = nSimulationResults(config)
    
    println("Testing nHive initial state...")
    @test_with_counter all(hive.current_task_values .== 0)
    @test_with_counter all(hive.current_suppression_values .== false)
    @test_with_counter all(hive.suppression_starting_times .== 0.0)
    @test_with_counter all(hive.current_epoch_production_count .== 0)
    @test_with_counter all(hive.current_epoch_degeneration_count .== 0)
    @test_with_counter all(hive.current_epoch_suppression_count .== 0)
    @test_with_counter all(hive.current_epoch_resolution_count .== 0)
    @test_with_counter hive.current_time == 0.0
    @test_with_counter hive.current_epoch == 0
    
    println("Testing nSimulationResults initial state...")
    @test_with_counter all(results.bees_tasks_history .== -1)  # Initialized with -1
    @test_with_counter all(results.bees_suppression_history .== false)
    @test_with_counter all(results.production_count_history .== 0)
    @test_with_counter all(results.degeneration_count_history .== 0)
    @test_with_counter all(results.suppression_count_history .== 0)
    @test_with_counter all(results.resolution_count_history .== 0)
    @test_with_counter all(results.total_production_events .== 0)
    @test_with_counter all(results.total_degeneration_events .== 0)
    @test_with_counter all(results.total_suppression_events .== 0)
    @test_with_counter all(results.total_resolution_events .== 0)
    @test_with_counter results.final_time == 0.0
    @test_with_counter results.total_events == 0
    
    println("Testing config storage...")
    @test_with_counter hive.config.n_bees == 3
    @test_with_counter hive.config.n_tasks == 2
    @test_with_counter results.config.n_bees == 3
    @test_with_counter results.config.n_tasks == 2
    
    println("✅ Initial state tests completed")
end

"""
Test edge cases and boundary conditions.
"""
function test_edge_cases()
    println("\n=== Testing Edge Cases ===")
    
    println("Testing minimal configuration (1 bee, 1 task)...")
    @test_with_counter begin
        params = nHiveConfigParams(n_bees=1, n_tasks=1, max_simulation_time=1.0)
        config = create_nhive_config(params)
        hive = nHive(config)
        results = nSimulationResults(config)
        
        size(hive.current_task_values) == (1, 1) &&
        size(results.bees_tasks_history, 1) == 1 &&
        size(results.bees_tasks_history, 2) == 1
    end
    
    println("Testing large but reasonable configuration...")
    @test_with_counter begin
        params = nHiveConfigParams(n_bees=1000, n_tasks=100)
        config = create_nhive_config(params)
        hive = nHive(config)
        results = nSimulationResults(config)
        
        size(hive.current_task_values) == (1000, 100) &&
        length(results.total_production_events) == 100
    end
    
    println("Testing very short simulation time...")
    @test_with_counter begin
        params = nHiveConfigParams(max_simulation_time=0.001, record_history_interval=0.001)
        config = create_nhive_config(params)
        results = nSimulationResults(config)
        
        # Should have at least 2 time points (0 + 1)
        size(results.bees_tasks_history, 3) >= 2
    end
    
    println("✅ Edge case tests completed")
end

"""
Run all tests and provide summary.
"""
function run_all_tests()
    println("🧪 Multi-Task Hive Simulation Struct Tests")
    println("=" ^ 50)
    
    global passed_tests = 0
    global total_tests = 0
    
    try
        test_basic_construction()
        test_validation()
        test_array_dimensions()
        test_task_flexibility()
        test_bee_flexibility()
        test_initial_state()
        test_edge_cases()
        
        println("\n" * "=" ^ 50)
        println("🎉 TEST SUMMARY")
        println("Passed: $passed_tests/$total_tests tests")
        
        if passed_tests == total_tests
            println("✅ ALL TESTS PASSED! Your multi-task setup is working correctly.")
        else
            println("❌ Some tests failed. Please check the output above.")
        end
        
    catch e
        println("\n❌ Test suite failed with error: $e")
        println("Please check your struct definitions and try again.")
        rethrow(e)
    end
end

# Run the tests when this file is executed
if abspath(PROGRAM_FILE) == @__FILE__
    run_all_tests()
end