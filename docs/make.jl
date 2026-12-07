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
        "Convenience Wrappers" => "wrappers.md",
        "Builder API" => "builder.md",
        "Verification" => "verification.md",
        "Benchmarks" => "benchmarks.md",
        "AI Signoff Report" => "aisignoff.md",
    ],
)

deploydocs(;
    repo="github.com/industrial-math/HyperCloud.jl",
    devbranch="main",
    push_preview = true,
)
