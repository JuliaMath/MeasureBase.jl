using TOML

root = dirname(@__DIR__)
path = joinpath(root, "test", "Project.toml")
project = TOML.parsefile(path)
changed = false

if Sys.WORD_SIZE == 64 && (Sys.islinux() || Sys.isapple()) && isempty(VERSION.prerelease)
    project["deps"]["Reactant"] = TOML.parsefile(joinpath(root, "Project.toml"))["weakdeps"]["Reactant"]
    changed = true
end

# Mooncake caps `[compat]` at Julia 1.13 (`Compiler.WorldView` was removed in 1.14).
if VERSION >= v"1.14-" || !isempty(VERSION.prerelease)
    delete!(project["deps"], "Mooncake")
    changed = true
end

if changed
    open(io -> TOML.print(io, project; sorted = true), path, "w")
end
