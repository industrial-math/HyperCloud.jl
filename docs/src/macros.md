# Execution Macros

The macros are the main user interface. They resolve a configuration by name, run it, and
handle plugin loading and world-age issues for you.

## Global settings

| Setter | Meaning |
|:-------|:--------|
| [`set_config_paths!`](@ref)`(paths; root)` | Folders searched recursively for `name.jl` (default `["configs", "experiments"]`), below the project `root` (default: `PDEStudioCore.get_save_path()`). |
| [`set_bonito_server!`](@ref)`(; url, port, proxy)` | Server settings for browser plots with `WGLMakie`. |

E.g. `set_config_paths!(["my_cases"])`; an argument left out keeps its value, and both return the current settings.

## `@sim`

```julia
@sim name
@sim "name"
@sim :name
@sim name dry_run = true                  # options are passed on to run_all_simulations
```

Runs the configuration returned by `name()`:

1. If a function `name` exists in the calling module, it is used (by the same rule as a file, below: it takes no
   arguments).
2. Otherwise the macro searches the configuration search paths for `name.jl` and includes it. The file ends with the
   `SimulationConfig`, or with a function without arguments that returns it (e.g. `function name() … end`), which is
   called. A function with arguments, also optional (`name(N = 12)`) or keyword ones, and any other last value are
   refused with an `ArgumentError` (PDEStudioCore's `load_config_file`, which PDEStudio uses too).
3. The call goes through `Base.invokelatest`, so functions defined by a freshly included file
   work in the same session.
4. A configuration loaded from a file gets that file as the last of its `sources` (moved there if it lists the
   file elsewhere, added otherwise): the run includes it after the helper files, so it may use and override what
   they define, and records its digest (PDEStudioCore's sources contract).

If neither exists, `@sim` throws an `ErrorException`.

`@sim` returns PDEStudioCore's `RunSummary`, which the REPL prints as a short report: what ran, what was taken from
the cache, what produced nothing or failed (with the error message), and what was made with other code. Options
after the name override the defaults `force_overwrite = false`, `calculate_stats = true`:

- `dry_run = true` reports what would run and writes nothing;
- `force_overwrite = true` recomputes every method;
- `on_changed_sources = :recompute` recomputes cached results made with another HyperCloud version (`:warn`, the
  default, keeps them with a warning; `:ignore` keeps them silently). PDEStudioCore compares the version of the
  solver's own package only, so results made with another **HyperCloudCore** version are not detected; their
  version is in `sim.metadata[:hypercloudcore]` (see [Simulation Engine](@ref)).

!!! note "Failed runs do not abort a batch"
    The simulation runners catch exceptions, log them with `@error`, and return `nothing`.
    A batch therefore continues past a failing method; the `RunSummary` lists such methods under
    "produced nothing", and the log has the error.

## `@plot`

```julia
@plot
@plot name
```

Opens the PDEStudio viewer. With `name`, the configuration is resolved like in `@sim`, passed
to the viewer with `set_sim_config!`, and computed (or loaded from cache).

A function of the module (`@plot euler_1d_sod`) is handed to the viewer as it is. PDEStudio remembers it as the
configuration's *blueprint*: a CSV exported from the viewer names the function (`blueprint_function`), and loading
that CSV calls the function again and applies the file's values, so the configuration gets its objects (boundary
conditions and other structs) back. Only functions that the target module defines (HyperCloud's, such as its
examples) can be blueprints: a function you define in `Main` is bound without one, and its exports hold values only.

A configuration file is handed to the viewer as its path: PDEStudio loads it (in HyperCloud, the target module),
records the files it includes, and its exports get a blueprint folder with that code (see PDEStudio's *File
Operations*).

The backend is chosen from what is loaded in the calling module:

- `GLMakie`: a local window.
- `WGLMakie`: plots are served by a Bonito server (configured once per session with the
  settings of `set_bonito_server!`). If Bonito itself is not loaded, a warning is printed.
- Neither: a warning is printed and the figure is returned without being displayed.

## `@backup`

```julia
@backup name
```

Copies the file that defines `name` into the `backups` folder of the first of the configuration search paths
below the project root (`configs/backups` with the default settings, wherever the file itself lies), with a
timestamp in the file name (`name_YYYYMMDD_HHMMSS.jl`). `name` is resolved as in `@sim`: for a function of
the calling module, the file of its first method is copied. Use it to archive the exact configuration
behind a result.

## API

```@docs
@sim
@plot
@backup
set_config_paths!
set_bonito_server!
```
