"""
Test suite for multi-task hive simulation methods.

This file tests all the rate calculation and state modification functions
to ensure they work correctly with the flexible multi-task system.

Usage: julia test_methods.jl
"""

# Include the required files
include("src/compact_def.jl")
include("src/methods.jl")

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
Test basic rate calculation functions.
"""
function test_rate_functions()
    println("\n=== Testing Rate Calculation Functions ===")
    
    # Create test data
    n_bees, n_tasks = 3, 2
    current_task_values = [2 1; 0 3; 1 0]  # 3 bees, 2 tasks
    current_suppression_values = [false true; true false; false false]  # 3 bees, 2 tasks
    suppression_starting_times = [0.0 5.0; 3.0 0.0; 0.0 0.0]
    current_time = 10.0
    
    println("Testing get_production_rates...")
    @test_with_counter begin
        production_rates = get_production_rates(current_suppression_values, 0.5)
        size(production_rates) == (3, 2) &&
        production_rates[1, 1] == 0.5 &&  # not suppressed
        production_rates[1, 2] == 0.0 &&  # suppressed
        production_rates[2, 1] == 0.0 &&  # suppressed
        production_rates[2, 2] == 0.5     # not suppressed
    end
    
    println("Testing get_degeneration_rates...")
    @test_with_counter begin
        degeneration_rates = get_degeneration_rates(current_task_values, 0.1)
        size(degeneration_rates) == (3, 2) &&
        abs(degeneration_rates[1, 1] - 0.2) < 1e-10 &&  # 2 * 0.1
        abs(degeneration_rates[1, 2] - 0.1) < 1e-10 &&  # 1 * 0.1
        abs(degeneration_rates[2, 1] - 0.0) < 1e-10 &&  # 0 * 0.1
        abs(degeneration_rates[2, 2] - 0.3) < 1e-10     # 3 * 0.1
    end
    
    println("Testing get_resolve_suppression_rates...")
    @test_with_counter begin
        resolve_rates = get_resolve_suppression_rates(
            current_suppression_values, suppression_starting_times, 
            0.2, 5.0, current_time
        )
        size(resolve_rates) == (3, 2) &&
        resolve_rates[1, 1] == 0.0 &&  # not suppressed
        resolve_rates[1, 2] == 0.2 &&  # suppressed, elapsed time = 10 - 5 = 5 >= 5, so resolves
        resolve_rates[2, 1] == 0.2 &&  # suppressed, elapsed time = 10 - 3 = 7 >= 5, so resolves
        resolve_rates[2, 2] == 0.0     # not suppressed
    end
    
    println("✅ Rate calculation tests completed")
end

"""
Test interaction kernel function.
"""
function test_interaction_kernel()
    println("\n=== Testing Interaction Kernel ===")
    
    # Create test configuration
    config = nHiveConfigParams(
        n_bees=2, n_tasks=2,
        lambda_sensitivity=1.0,
        interaction_kernel_prefactor_type=:standard_prefactor,
        interaction_kernel_heaviside_arg_type=:difference
    ) |> create_nhive_config
    
    bee1_tasks = [2, 1]
    bee2_tasks = [1, 3]
    
    println("Testing interaction_kernel with standard settings...")
    @test_with_counter begin
        # Test task 1: prefactor = 2*1=2, sigmoid_arg = 1-2=-1, sigmoid ≈ 0.27
        kernel_val = interaction_kernel(bee1_tasks, bee2_tasks, 1, config)
        kernel_val isa Float64 && kernel_val > 0.0 && kernel_val < 2.0
    end
    
    println("Testing interaction_kernel with different task...")
    @test_with_counter begin
        # Test task 2: prefactor = 1*3=3, sigmoid_arg = 3-1=2, sigmoid ≈ 0.88
        kernel_val = interaction_kernel(bee1_tasks, bee2_tasks, 2, config)
        kernel_val isa Float64 && kernel_val > 2.0  # Should be larger due to positive sigmoid_arg
    end
    
    println("✅ Interaction kernel tests completed")
end

"""
Test get_interaction_rates function.
"""
function test_interaction_rates()
    println("\n=== Testing Interaction Rates ===")
    
    # Create test configuration
    config = nHiveConfigParams(
        n_bees=3, n_tasks=2,
        interaction_rate=0.1,
        lambda_sensitivity=1.0,
        interaction_kernel_prefactor_type=:standard_prefactor,
        interaction_kernel_heaviside_arg_type=:difference
    ) |> create_nhive_config
    
    current_task_values = [2 1; 0 3; 1 0]  # 3 bees, 2 tasks
    
    println("Testing get_interaction_rates dimensions...")
    @test_with_counter begin
        interaction_rates = get_interaction_rates(current_task_values, config)
        size(interaction_rates) == (3, 3, 2)  # (n_bees, n_bees, n_tasks)
    end
    
    println("Testing no self-interaction...")
    @test_with_counter begin
        interaction_rates = get_interaction_rates(current_task_values, config)
        interaction_rates[1, 1, 1] == 0.0 &&
        interaction_rates[2, 2, 1] == 0.0 &&
        interaction_rates[3, 3, 2] == 0.0
    end
    
    println("Testing interaction rate scaling...")
    @test_with_counter begin
        interaction_rates = get_interaction_rates(current_task_values, config)
        # All non-self interactions should be scaled by config.interaction_rate
        all_rates = [interaction_rates[i, j, k] for i in 1:3, j in 1:3, k in 1:2 if i != j]
        all(rate -> rate >= 0.0, all_rates)  # All rates should be non-negative
    end
    
    println("✅ Interaction rates tests completed")
end

"""
Test state modification functions.
"""
function test_state_modifications()
    println("\n=== Testing State Modification Functions ===")
    
    # Create test arrays
    current_task_values = [2 1; 0 3; 1 0]
    current_suppression_values = [false true; true false; false false]
    suppression_starting_times = [0.0 5.0; 3.0 0.0; 0.0 0.0]
    current_time = 10.0
    
    println("Testing produce_gene!...")
    @test_with_counter begin
        test_values = copy(current_task_values)
        original_val = test_values[1, 1]
        produce_gene!(test_values, 1, 1)
        test_values[1, 1] == original_val + 1
    end
    
    println("Testing degenerate_gene! with positive value...")
    @test_with_counter begin
        test_values = copy(current_task_values)
        original_val = test_values[1, 1]  # Should be 2
        degenerate_gene!(test_values, 1, 1)
        test_values[1, 1] == original_val - 1
    end
    
    println("Testing degenerate_gene! with zero value...")
    @test_with_counter begin
        test_values = copy(current_task_values)
        original_val = test_values[2, 1]  # Should be 0
        degenerate_gene!(test_values, 2, 1)
        test_values[2, 1] == 0  # Should remain 0
    end
    
    println("Testing suppress_gene!...")
    @test_with_counter begin
        test_suppression = copy(current_suppression_values)
        test_times = copy(suppression_starting_times)
        suppress_gene!(test_suppression, test_times, 3, 1, current_time)
        test_suppression[3, 1] == true && test_times[3, 1] == current_time
    end
    
    println("Testing resolve_suppression!...")
    @test_with_counter begin
        test_suppression = copy(current_suppression_values)
        test_times = copy(suppression_starting_times)
        resolve_suppression!(test_suppression, test_times, 1, 2)
        test_suppression[1, 2] == false && test_times[1, 2] == 0.0
    end
    
    println("✅ State modification tests completed")
end

"""
Test edge cases and error conditions.
"""
function test_edge_cases()
    println("\n=== Testing Edge Cases ===")
    
    println("Testing with minimal configuration (1 bee, 1 task)...")
    @test_with_counter begin
        config = nHiveConfigParams(n_bees=1, n_tasks=1) |> create_nhive_config
        current_task_values = reshape([5], 1, 1)
        
        production_rates = get_production_rates(reshape([false], 1, 1), 0.5)
        degeneration_rates = get_degeneration_rates(current_task_values, 0.1)
        interaction_rates = get_interaction_rates(current_task_values, config)
        
        size(production_rates) == (1, 1) &&
        size(degeneration_rates) == (1, 1) &&
        size(interaction_rates) == (1, 1, 1) &&
        interaction_rates[1, 1, 1] == 0.0  # No self-interaction
    end
    
    println("Testing with larger configuration (5 bees, 4 tasks)...")
    @test_with_counter begin
        config = nHiveConfigParams(n_bees=5, n_tasks=4) |> create_nhive_config
        current_task_values = rand(0:5, 5, 4)
        current_suppression_values = rand(Bool, 5, 4)
        
        production_rates = get_production_rates(current_suppression_values, 0.5)
        degeneration_rates = get_degeneration_rates(current_task_values, 0.1)
        interaction_rates = get_interaction_rates(current_task_values, config)
        
        size(production_rates) == (5, 4) &&
        size(degeneration_rates) == (5, 4) &&
        size(interaction_rates) == (5, 5, 4)
    end
    
    println("Testing with zero task values...")
    @test_with_counter begin
        config = nHiveConfigParams(n_bees=2, n_tasks=2) |> create_nhive_config
        zero_values = zeros(Int, 2, 2)
        
        degeneration_rates = get_degeneration_rates(zero_values, 0.1)
        interaction_rates = get_interaction_rates(zero_values, config)
        
        all(degeneration_rates .== 0.0) &&
        all(interaction_rates .== 0.0)  # Should be zero when no task values
    end
    
    println("✅ Edge case tests completed")
end

"""
Test integration between functions.
"""
function test_integration()
    println("\n=== Testing Function Integration ===")
    
    println("Testing complete workflow...")
    @test_with_counter begin
        # Create a small simulation setup
        config = nHiveConfigParams(n_bees=2, n_tasks=2) |> create_nhive_config
        hive = nHive(config)
        
        # Modify some values
        produce_gene!(hive.current_task_values, 1, 1)
        produce_gene!(hive.current_task_values, 2, 2)
        suppress_gene!(hive.current_suppression_values, hive.suppression_starting_times, 1, 2, 5.0)
        
        # Calculate rates
        production_rates = get_production_rates(hive.current_suppression_values, config.production_rate)
        degeneration_rates = get_degeneration_rates(hive.current_task_values, config.degeneration_rate)
        interaction_rates = get_interaction_rates(hive.current_task_values, config)
        
        # Verify everything has correct dimensions
        size(production_rates) == (2, 2) &&
        size(degeneration_rates) == (2, 2) &&
        size(interaction_rates) == (2, 2, 2) &&
        hive.current_task_values[1, 1] == 1 &&  # Gene was produced
        hive.current_suppression_values[1, 2] == true  # Gene was suppressed
    end
    
    println("✅ Integration tests completed")
end

"""
Run all tests and provide summary.
"""
function run_all_tests()
    println("🧪 Multi-Task Hive Simulation Methods Tests")
    println("=" ^ 50)
    
    global passed_tests = 0
    global total_tests = 0
    
    try
        test_rate_functions()
        test_interaction_kernel()
        test_interaction_rates()
        test_state_modifications()
        test_edge_cases()
        test_integration()
        
        println("\n" * "=" ^ 50)
        println("🎉 TEST SUMMARY")
        println("Passed: $passed_tests/$total_tests tests")
        
        if passed_tests == total_tests
            println("✅ ALL TESTS PASSED! Your multi-task methods are working correctly.")
        else
            println("❌ Some tests failed. Please check the output above.")
        end
        
    catch e
        println("\n❌ Test suite failed with error: $e")
        println("Please check your method implementations and try again.")
        rethrow(e)
    end
end

# Run the tests when this file is executed
if abspath(PROGRAM_FILE) == @__FILE__
    run_all_tests()
end