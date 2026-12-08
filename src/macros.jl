export set_bonito_server!, set_config_paths!

# The settings of the plotting server (`set_bonito_server!`) and whether it is configured
const BONITO_LISTEN_URL = Ref("0.0.0.0")
const BONITO_LISTEN_PORT = Ref(9384)
const BONITO_PROXY_URL = Ref("")
const BONITO_IS_CONFIGURED = Ref(false)

# The configuration search paths and their root (`set_config_paths!`)
const CONFIG_SEARCH_PATHS = Ref{Vector{String}}(["configs", "experiments"])
const CONFIG_ROOT_OVERWRITE = Ref{String}("")

"""
    set_bonito_server!(; url = nothing, port = nothing, proxy = nothing) -> (; url, port, proxy)

Where the Bonito server of browser plots with `WGLMakie` (`@plot`) listens: `url` (default `"0.0.0.0"`), `port`
(default 9384) and the `proxy` URL under which the browser reaches it (default `""`: `http://localhost:<port>`,
filled in at the first `@plot`). An argument left out keeps its value; returns the settings. The server is
configured once per session, at the first `@plot` with `WGLMakie` and `Bonito` loaded: set them before that.
"""
function set_bonito_server!(; url::Union{Nothing, AbstractString} = nothing, port::Union{Nothing, Integer} = nothing,
                            proxy::Union{Nothing, AbstractString} = nothing)
    url === nothing || (BONITO_LISTEN_URL[] = String(url))
    port === nothing || (BONITO_LISTEN_PORT[] = Int(port))
    proxy === nothing || (BONITO_PROXY_URL[] = String(proxy))
    return (url = BONITO_LISTEN_URL[], port = BONITO_LISTEN_PORT[], proxy = BONITO_PROXY_URL[])
end

"""
    set_config_paths!(paths = nothing; root = nothing) -> (; paths, root)

The folders `@sim`, `@plot` and `@backup` search recursively for a configuration file `name.jl` (default
`["configs", "experiments"]`; a single folder may be given as a string), below the project `root` (default `""`:
PDEStudioCore's save path, `get_save_path()`). An argument left out keeps its value; returns the settings.
"""
function set_config_paths!(paths::Union{Nothing, AbstractString, AbstractVector{<:AbstractString}} = nothing;
                           root::Union{Nothing, AbstractString} = nothing)
    paths === nothing || (CONFIG_SEARCH_PATHS[] = paths isa AbstractString ? [String(paths)] : String.(paths))
    root === nothing || (CONFIG_ROOT_OVERWRITE[] = String(root))
    return (paths = copy(CONFIG_SEARCH_PATHS[]), root = CONFIG_ROOT_OVERWRITE[])
end

"""
    _launch_and_display_plotter(mod::Module)

Internal helper function to check backends in the calling module, configure 
Bonito (if loaded), and trigger the main plot display. Returns the figure, or `nothing` if the calling
module has no plotter loaded.
"""
function _launch_and_display_plotter(mod::Module)
    if isdefined(mod, :launch_plotter) && isdefined(mod, :set_sim_config!)
        if isempty(BONITO_PROXY_URL[]); BONITO_PROXY_URL[] = "http://localhost:$(BONITO_LISTEN_PORT[])" end
        
        # --- Dynamic Backend Activation & Server Setup ---
        if isdefined(mod, :WGLMakie)
            if isdefined(mod, :Bonito)
                if !BONITO_IS_CONFIGURED[]
                    mod.Bonito.configure_server!(
                        listen_url = BONITO_LISTEN_URL[],
                        listen_port = BONITO_LISTEN_PORT[],
                        proxy_url = BONITO_PROXY_URL[]
                    )
                    BONITO_IS_CONFIGURED[] = true
                end
            else
                @warn "WGLMakie is loaded, but Bonito is not! Default Bonito settings are used. Please run `using Bonito` to configure the web server."
            end
            @info "Bonito server listens on $(BONITO_LISTEN_URL[]):$(BONITO_LISTEN_PORT[]). Visit $(BONITO_PROXY_URL[])/browser-display to see the plots." 
            mod.WGLMakie.activate!()
            
        elseif isdefined(mod, :GLMakie)
            mod.GLMakie.activate!()
        else
            @warn "No Makie backend found! Please run `using GLMakie` or `using WGLMakie`."
        end

        # --- Launch and Display ---
        fig = Base.invokelatest(() -> mod.launch_plotter())
        return fig
    else
        @warn "Please run `using PDEStudio` first to enable plotting."
        return nothing
    end
end

"""
    _get_user_project_root()

Root directory below which the configuration search paths are searched: the `root` of [`set_config_paths!`](@ref)
if it is set, otherwise the PDEStudioCore save path (`get_save_path()`, the working directory by default).
"""
function _get_user_project_root()
    isempty(CONFIG_ROOT_OVERWRITE[]) || return CONFIG_ROOT_OVERWRITE[]
    return get_save_path()
end

"""
    resolve_config_path(name::AbstractString)

Recursively searches for the configuration file `name.jl` across the search paths of [`set_config_paths!`](@ref).
"""
function resolve_config_path(name::AbstractString)
    root = _get_user_project_root()
    target_file = "$(name).jl"
    
    for folder in CONFIG_SEARCH_PATHS[]
        search_base = joinpath(root, folder)
        if !isdir(search_base)
            continue
        end
        
        # Completely recursive search
        for (current_dir, dirs, files) in walkdir(search_base)
            if target_file in files
                found_path = joinpath(current_dir, target_file)
                @info "Loading plugin config from: $found_path"
                return found_path
            end
        end
    end
    
    error("Simulation setup for '$name' not found recursively in any of the configured search paths:$(CONFIG_SEARCH_PATHS[])")
end

"""
    backup_config(original_path::AbstractString, base_name::AbstractString)

Copies the executed file to a `backups` subfolder within the primary configuration directory.
"""
function backup_config(original_path::AbstractString, base_name::AbstractString)
    if !isfile(original_path)
        error("Source file for '$base_name' not found:$original_path")
    end

    root = _get_user_project_root()
    timestamp = Dates.format(Dates.now(), "yyyymmdd_HHMMSS")
    
    # Default to the first configured search path for saving backups
    backup_folder = isempty(CONFIG_SEARCH_PATHS[]) ? "configs" : first(CONFIG_SEARCH_PATHS[])
    backup_dir = joinpath(root, backup_folder, "backups")
    mkpath(backup_dir)
    
    backup_name = "$(base_name)_$(timestamp).jl"
    backup_path = joinpath(backup_dir, backup_name)
    
    cp(original_path, backup_path, force=true)
    @info "Archived config file for plotting/reproducibility: $backup_name"
    
    return backup_path
end

# Fallback method to extract the path directly from a Function object
function backup_config(func::Function, base_name::AbstractString)
    mths = methods(func)
    if isempty(mths)
        error("Could not find any methods for function '$base_name'.")
    end
    original_path = String(first(mths).file)
    return backup_config(original_path, base_name)
end
# =========================================================================
# MACRO UTILITIES
# =========================================================================

# Helper to normalize macro inputs (bare words, strings, or symbols) into a pure Symbol
_normalize_macro_name(name) = name isa QuoteNode ? name.value : Symbol(name)

"""
    @sim name [key = value ...]

Evaluates the configuration and runs the simulation. Checks the local module scope first; 
if not found, dynamically loads the configuration from the user's configured search paths.
Accepts strings (`"name"`), bare words (`name`), or symbols (`:name`). A configuration file ends with the
`SimulationConfig` or a function without arguments that returns it (a function with arguments, also optional or
keyword ones, is an error). A configuration loaded from a file gets that file as the last of its `sources` (moved there if it lists the file elsewhere): the run includes it after the helper
files, so it may use and override what they define.

Returns PDEStudioCore's `RunSummary` (what ran, was cached, failed or was made with other code), which the REPL
shows as a short report. Options after the name are passed to `run_all_simulations` and override the defaults
`force_overwrite = false`, `calculate_stats = true`, e.g. `@sim euler_1d_sod dry_run = true` (report what would
run, write nothing), `@sim euler_1d_sod on_changed_sources = :recompute` or `@sim euler_1d_sod force_overwrite = true`.
"""
macro sim(name, opts...)
    all(o -> o isa Expr && o.head === :(=) && o.args[1] isa Symbol, opts) ||
        throw(ArgumentError("@sim: options after the name must be `key = value`, got $(join(opts, ", "))"))
    keys_ = [o.args[1] for o in opts]
    allunique(keys_) || throw(ArgumentError("@sim: option(s) given twice: $(join(unique(filter(k -> count(==(k), keys_) > 1, keys_)), ", "))"))
    kw = Expr(:tuple, Expr(:parameters, (Expr(:kw, o.args[1], esc(o.args[2])) for o in opts)...))   # (; key = value, ...)
    mod = __module__
    raw_sym = _normalize_macro_name(name)
    name_sym = QuoteNode(raw_sym)
    name_str = string(raw_sym)
    
    return quote
        local config
        local is_local = isdefined($mod,$name_sym)
        
        if is_local
            # 1. The function defined in the user's local scope (by the same rule as a file: a refused file that
            #    defined it is refused again; PDEStudioCore's `to_simulation_config`)
            config = HyperCloud.to_simulation_config($(esc(raw_sym)), $name_str)
        else
            # 2. Plugin Fallback: Include the file directly into the user's module.
            path = HyperCloud.resolve_config_path($name_str)
            # (PDEStudioCore's `load_config_file`: the file ends with the configuration, or a function without
            # arguments that returns it, and is the last of its sources, included after the helpers by the run)
            config = HyperCloud.load_config_file(path; mod = $mod)
        end
        
        opts = merge((force_overwrite = false, calculate_stats = true), $kw)
        Base.invokelatest(() -> run_all_simulations(config; opts...))
    end
end

"""
    @backup name

Manually triggers a backup of the source file where the configuration function or script `name` is defined.
"""
macro backup(name)
    mod = __module__
    raw_sym = _normalize_macro_name(name)
    name_sym = QuoteNode(raw_sym)
    name_str = string(raw_sym)

    return quote
        local is_local = isdefined($mod,$name_sym)
        
        if is_local
            HyperCloud.backup_config($(esc(raw_sym)),$name_str)
        else
            path = HyperCloud.resolve_config_path($name_str)
            HyperCloud.backup_config(path,$name_str)
        end
    end
end

"""
    @plot()

Launches the PDEStudio plotter utilizing the active module's backend.
"""
macro plot()
    mod = __module__
    return quote
        HyperCloud._launch_and_display_plotter($mod)
    end
end

"""
    @plot name

Launches the PDEStudio plotter, loads the configuration from the function or plugin `name`, and forces a plot update.
A configuration file ends with the `SimulationConfig` or a function without arguments that returns it (see `@sim`).
A function of the module (`@plot euler_1d_sod`) is handed to the studio as it is, and a configuration file as its
path: PDEStudio remembers the function (or the file, with the files it includes) as the configuration's blueprint,
so exported CSV files name it and get the configuration's objects back. Only a function that the target module
defines (HyperCloud's own, e.g. its examples) can be a blueprint: a function defined elsewhere, e.g. in `Main`, is
bound without one.
"""
macro plot(name)
    mod = __module__
    raw_sym = _normalize_macro_name(name)
    name_sym = QuoteNode(raw_sym)
    name_str = string(raw_sym)

    return quote
        res = HyperCloud._launch_and_display_plotter($mod)
        if !isnothing(res)
            # Display GLMakie figure before changing it
            if !isdefined($mod, :WGLMakie); display(res) end
            
            local config
            local is_local = isdefined($mod,$name_sym)
            
            if is_local
                config = $(esc(raw_sym))
                # A function is bound as it is where the studio takes one (PDEStudio's `set_sim_config!(f)`): it
                # remembers the function as the configuration's blueprint, so exports name it and get the
                # configuration's objects (e.g. boundary conditions) back by calling it again.
                if !(config isa Function && hasmethod($mod.set_sim_config!, Tuple{typeof(config)}))
                    config = HyperCloud.to_simulation_config(config, $name_str)
                end
            else
                path = HyperCloud.resolve_config_path($name_str)
                # A file is handed to the studio as its path where it takes one (PDEStudio's `set_sim_config!(file)`):
                # it loads the file itself (in its target module), records the files it includes and remembers the
                # file as the configuration's blueprint, so exports copy the code and get the objects back.
                config = hasmethod($mod.set_sim_config!, Tuple{String}) ? String(path) :
                         HyperCloud.load_config_file(path; mod = $mod)
            end

            $mod.set_sim_config!(config)
            $mod.force_simulation()
        else
            @warn "Plotter returned nothing!" 
        end
        res
    end
end