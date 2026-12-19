using Documenter
using DocumenterInterLinks
using HyperCloud

# Cross-references into the numerical core, e.g. [`reserve!`](@extref HyperCloudCore).
# HYPERCLOUDCORE_INVENTORY overrides the inventory, e.g. with a local HyperCloudCore.jl/docs/build/objects.inv
# to check references to names that are not deployed yet.
links = InterLinks(
    "HyperCloudCore" => (
        "https://www.industrial-mathematics.org/HyperCloudCore.jl/dev/",
        get(ENV, "HYPERCLOUDCORE_INVENTORY", "https://www.industrial-mathematics.org/HyperCloudCore.jl/dev/objects.inv"),
    ),
)

# The changelog page shows the root CHANGELOG.md. Julia's Markdown has no link reference definitions, so the
# reference lines are dropped, and every version heading gets a plain anchor and its compare link below it.
let text = read(joinpath(@__DIR__, "..", "CHANGELOG.md"), String)
    refs = Dict(m[1] => m[2] for m in eachmatch(r"^\[([^\]]+)\]: (\S+)$"m, text))
    text = replace(text, r"^\[[^\]]+\]: \S+\n?"m => "")
    text = replace(text, r"^## \[[^\]]+\].*$"m => function (line)
        version, rest = match(r"^## \[([^\]]+)\](.*)$", line)
        link = haskey(refs, version) ? "\n\n[Changes on GitHub]($(refs[version]))" : ""
        "## [$version$rest](@id changelog-$version)$link"
    end)
    write(joinpath(@__DIR__, "src", "changelog.md"), rstrip(text) * "\n")
end

makedocs(;
    modules=[HyperCloud],
    # Explicit, so the build does not depend on the name or URL of the `origin` remote.
    repo=Remotes.GitHub("industrial-math", "HyperCloud.jl"),
    plugins=[links],
    authors="Pascal Jung",
    sitename="HyperCloud.jl",
    checkdocs = :exports,
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://www.industrial-mathematics.org/HyperCloud.jl",
        edit_link="main",
        # The sidebar logo needs no entry here: Documenter shows docs/src/assets/logo.svg (and logo-dark.svg for the
        # dark themes) automatically. `assets` only takes CSS/JS files and favicons.
        assets = [asset("assets/favicon.png", class = :ico, islocal = true)],
        sidebar_sitename = true,
    ),
    pages=[
        "Home" => "index.md",
        "Examples" => "examples.md",
        "Configuration Reference" => "configuration.md",
        "Execution Macros" => "macros.md",
        "Simulation Engine" => "simulation.md",
        "Time Integration" => "time_integration.md",
        "Time Step of Kinetic Runs" => "time_step_kinetic.md",
        "Initial Conditions" => "ICs.md",
        "PDEs" => [
            "Architecture" => "PDEs/main.md",
            "Linear Advection" => "PDEs/advection.md",
            "Burgers" => "PDEs/burgers.md",
            "Euler" => "PDEs/euler.md",
            "BGK" => "PDEs/bgk.md",
        ],
        "Source Terms" => [
            "Kinetic Relaxation" => "SourceTerms/kinetic.md",
        ],
        "Walls and Moving Boundaries" => "walls.md",
        "Geometry from CAD Files" => "cad_geometry.md",
        "Convenience Wrappers" => "wrappers.md",
        "Builder API" => "builder.md",
        "Verification" => "verification.md",
        "Benchmarks" => "benchmarks.md",
        "Changelog" => "changelog.md",
        "AI Signoff Report" => "aisignoff.md",
    ],
)

deploydocs(;
    repo="github.com/industrial-math/HyperCloud.jl",
    devbranch="main",
    push_preview = true,
)
