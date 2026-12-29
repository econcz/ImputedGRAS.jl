using Documenter
using ImputedGRAS

makedocs(;
    sitename = "ImputedGRAS.jl",
    authors = "Ilya Bolotov",
    modules = [ImputedGRAS],
    repo = Remotes.GitHub("econcz", "ImputedGRAS.jl"),
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://econcz.github.io/ImputedGRAS.jl",
        edit_link = "main",
        size_threshold = 400 * 2^10,
    ),
    pages = [
        "Home" => "index.md",
        "How iGRAS Works" => "method.md",
        "Uncertain Totals, Subtotals and Standard Errors" => "uncertain.md",
        "Bayes" => "bayes.md",
        "Dynamic" => "dynamic.md",
        "Examples" => "examples.md",
        "User Reference" => "reference.md",
        "Troubleshooting and Limitations" => "troubleshooting.md",
        "Differences and Changes" => "versions.md",
        "Citing and License" => "citing.md",
        "API" => "api.md",
    ],
    checkdocs = :exports,
)

deploydocs(;
    repo = "github.com/econcz/ImputedGRAS.jl",
    devbranch = "main",
)
