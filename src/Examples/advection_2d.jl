export advection_2d

"""
    advection_2d() -> SimulationConfig

Advects a Gaussian pulse along the diagonal of a periodic square with RK2 and MUSCL2.
Uses characteristic tracing as the reference and runs one period for four grid seeds.
"""
function advection_2d()
    varied_params = create_varied_dict()
    push!(varied_params, :Grid_seed => [10, 100, 1000, 10000]) 
    
    base_methods = get_master_method_dict()
    
    sim_config = SimulationConfig(
        Dict{Symbol, Any}(
            # Global
            :snapshots => 25, 
            :remove_ghosts => false,
            :sim_func_name => :run_direct_simulation,
            :tmax => 10.0, 

            # Time Namespace
            :Time_CFL => 0.2, 
            
            # Grid & Domain Namespace
            :Grid_domain => :rectangular,
            :Grid_Ns => (50,50), 
            :Grid_mins => (-5.0,-5.0), 
            :Grid_maxs => (5.0,5.0),
            :Grid_periodic => true,
            :Grid_randomness_factor => (0.2,0.2),
            :Grid_seed => 42,
            :Grid_mover => :none,
            
            # Weight Namespace
            :Weight_name => :exponential,
            :Weight_alpha => 1.0,
            :Weight_range => 5.5,
            
            # IC Namespace
            :IC_name => :gauss,
            :IC_a => (1.0,),
            :IC_b => (0.0,0.0),
            :IC_width => 1.0,
            
            # PDE Namespace
            :PDE_name => :linear, 
            :PDE_velocities => ((1.0,),(1.0,)), 

            :Scheme_MLS_order => 2,
        ),
        base_methods,
        ["RK2MUSCL2"];
        varied = varied_params, reference = "analytical_solution"
    )
    return sim_config
end