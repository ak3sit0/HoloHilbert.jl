using Documenter
using HoloHilbert

DocMeta.setdocmeta!(HoloHilbert, :DocTestSetup, :(using HoloHilbert); recursive = true)

makedocs(;
    modules  = [HoloHilbert],
    sitename = "HoloHilbert.jl",
    checkdocs = :exports,
    authors  = "José Ángel",
    format   = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical  = "https://ak3sit0.github.io/HoloHilbert.jl",
    ),
    pages = [
        "Home"       => "index.md",
        "Guide"      => "guide.md",
        "Theory"     => "theory.md",
        "Benchmarks" => "benchmarks.md",
        "API"        => "api.md",
    ],
)

deploydocs(; repo = "github.com/ak3sit0/HoloHilbert.jl", devbranch = "main", push_preview = true)
