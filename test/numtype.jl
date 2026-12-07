# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

using Test

using MeasureBase
using MeasureBase: StdNormal, StdUniform, LebesgueBase, Lebesgue, Dirac
using MeasureBase: logdensity_def, logdensity_rel, weightedmeasure, superpose, logdensities, mbind
using Static: static
import ForwardDiff
import HeterogeneousComputing

struct _TreeAtom
    children::Vector{_TreeAtom}
end
struct _TreeRoot <: PrimitiveMeasure end
MeasureBase.insupportof(::_TreeRoot, x::_TreeAtom) = isempty(x.children)

struct _LabelVector <: AbstractVector{Char}
    labels::Vector{Char}
end
Base.size(x::_LabelVector) = size(x.labels)
Base.getindex(x::_LabelVector, i::Int) = x.labels[i]
const _label_precision = Ref{DataType}(Float64)
HeterogeneousComputing.real_numtype(::Type{_LabelVector}) = _label_precision[]

@testset "number type of log-densities" begin
    x = 0.5f0
    xf = randn(Float32, 3)
    uf = rand(Float32, 3)
    mix = superpose(weightedmeasure(log(0.3f0), StdNormal()), weightedmeasure(log(0.7f0), StdUniform()))

    @test @inferred(logdensityof(StdNormal(), x)) isa Float32
    @test @inferred(rootmeasure(0.3 * StdNormal())) === LebesgueBase()
    @test @inferred(logdensityof(StdNormal()^3, xf)) isa Float32
    @test @inferred(MeasureBase.unsafe_logdensityof(StdNormal()^3, xf)) isa Float32
    @test @inferred(logdensity_def(LebesgueBase()^3, xf)) isa Float32
    @test @inferred(logdensity_def(LebesgueBase(), x)) isa Float32
    @test @inferred(logdensity_rel(StdNormal(), StdUniform(), x)) isa Float32
    @test @inferred(logdensity_rel(StdNormal()^3, StdUniform()^3, uf)) isa Float32
    @test @inferred(logdensity_rel(StdNormal()^3, StdUniform()^3, xf)) isa Float32
    @test @inferred(logdensity_rel(Lebesgue(), Dirac(1f0), 2f0)) isa Float32
    @test @inferred(logdensity_rel(Dirac(1f0), Lebesgue(), 1f0)) isa Float32
    @test @inferred(logdensityof(Dirac(1f0), 1f0)) isa Float32
    @test @inferred(logdensityof(weightedmeasure(0.5f0, StdNormal())^3, xf)) isa Float32
    @test @inferred(logdensityof(weightedmeasure(static(0.5), StdNormal())^3, xf)) isa Float32
    @test @inferred(logdensityof(weightedmeasure(0.5, StdNormal()), x)) isa Float32
    @test @inferred(logdensityof(mix, x)) isa Float32
    @test @inferred(logdensityof(mix^3, uf)) isa Float32
    @test @inferred(logdensities(StdNormal(), randn(Float32, 4))) isa Vector{Float32}
    @test @inferred(logdensities(StdNormal()^3, randn(Float32, 3, 4))) isa Vector{Float32}

    # Weights that carry derivatives keep them:
    @test ForwardDiff.derivative(w -> logdensityof(weightedmeasure(w, StdNormal()), 0.3), 0.1) ≈ 1
    @test ForwardDiff.derivative(w -> logdensityof(weightedmeasure(w, StdNormal())^2, [0.3, 0.1]), 0.1) ≈ 2
end

@testset "densities on nonnumeric variates" begin
    leaf = _TreeAtom(_TreeAtom[])
    branch = _TreeAtom([leaf])
    atom = Dirac(leaf)
    counting = Counting(Set([leaf, branch]))

    @test @inferred(logdensityof(_TreeRoot(), leaf)) === 0.0
    @test logdensityof(_TreeRoot(), branch) == -Inf
    @test logdensities(atom, [leaf, branch]) == [0.0, -Inf]
    @test logdensity_rel(counting, atom, leaf) == 0
    @test logdensityof(weightedmeasure(0.5, counting)^2, [leaf, branch]) == 1
    @test logdensityof(superpose(atom, Dirac(branch)), leaf) == 0
    @test logdensityof(MeasureBase.restrict(==(leaf), counting), branch) == -Inf
    @test @inferred(logdensityof(Dirac('a'), 'b')) == -Inf
    @test logdensityof(Dirac(:(a + b)), :(a + b)) == 0
    @test @inferred(logdensityof(Dirac((leaf, 1f0)), (leaf, 1f0))) === 0f0

    dual = ForwardDiff.Dual(1f0, 1f0)
    tagged = (tree = leaf, coordinate = dual)
    @test @inferred(logdensityof(Dirac(tagged), tagged)) === zero(dual)

    labels = _LabelVector(['a'])
    for T in (Float32, Float64)
        _label_precision[] = T
        @test logdensityof(Dirac(labels), labels) === zero(T)
    end

    product = productmeasure((tree = atom, label = Dirac('a')))
    @test logdensities(product, (tree = [leaf, branch], label = ['a', 'a'])) == [0, -Inf]
end
