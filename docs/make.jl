# Use
#
#     DOCUMENTER_DEBUG=true julia --color=yes make.jl local [nonstrict] [fixdoctests]
#
# for local builds with Julia 1.11 or later.

VERSION >= v"1.11" || error("Building the documentation requires Julia 1.11 or later to identify public extension APIs.")

using Documenter
using Literate
using MeasureBase

# Doctest setup
DocMeta.setdocmeta!(MeasureBase, :DocTestSetup, :(using MeasureBase); recursive = true)

# Sorts docstrings into the sections of api.md. Functions of Base and other
# packages that MeasureBase extends count as exported API:
module MeasureBaseDocs
    using MeasureBase
    function api_section(obj)
        obj isa Union{Function,DataType,UnionAll,Module} || return :internal
        name = nameof(obj)
        if Base.isexported(MeasureBase, name) || !(parentmodule(obj) in (MeasureBase, MeasureBase.MeasureOperators))
            :exported
        elseif Base.ispublic(MeasureBase, name)
            :public
        else
            :internal
        end
    end
end

gen_content_dir = joinpath(@__DIR__, "src")
tutorial_src = joinpath(@__DIR__, "src", "tutorial_lit.jl")
Literate.markdown(tutorial_src, gen_content_dir, name = "tutorial", documenter = true, credit = true)
Literate.notebook(tutorial_src, gen_content_dir, execute = false, name = "measurebase_tutorial", documenter = true, credit = true)
Literate.script(tutorial_src, gen_content_dir, keep_comments = false, name = "measurebase_tutorial", documenter = true, credit = false)

implementing_src = joinpath(@__DIR__, "src", "implementing_measures_lit.jl")
Literate.markdown(implementing_src, gen_content_dir, name = "implementing_measures", documenter = true, credit = true)

makedocs(
    sitename = "MeasureBase",
    modules = [MeasureBase, MeasureBase.MeasureOperators],
    format = Documenter.HTML(
        prettyurls = !("local" in ARGS),
        canonical = "https://juliamath.github.io/MeasureBase.jl/stable/",
    ),
    pages = [
        "Home" => "index.md",
        "Installation" => "installation.md",
        "Migrating from 0.14" => "migration.md",
        "Tutorial" => "tutorial.md",
        "Implementing measures" => "implementing_measures.md",
        "Concepts" => "concepts.md",
        "API" => "api.md",
        "Extension API" => "extensions.md",
        "Internals" => "internals.md",
        "Developer instructions" => "developing.md",
        "LICENSE" => "LICENSE.md",
    ],
    doctest = ("fixdoctests" in ARGS) ? :fix : true,
    linkcheck = !("nonstrict" in ARGS),
    warnonly = ("nonstrict" in ARGS),
)

deploydocs(
    repo = "github.com/JuliaMath/MeasureBase.jl.git",
    forcepush = true,
    push_preview = true,
)
