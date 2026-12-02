module WIMEBM # EnergyBalanceModel.

using ..Infrastructure, ..Utilities

import ..MIZEBM
import InteractiveUtils as IU
import Integrals as Intgr
import NonlinearSolve as NlinSol

struct WavenumberCache{T<:AbstractFloat}
    key::UInt # hash of (T, freqs, Gamma, abstal, par)
    dh::T
    hmax::T
    wavenumber::Matrix{Complex{T}} # freqs × hs
end

const _wavenumber_ice_cache_ref = Ref{NTuple{2,WavenumberCache}}()

function dispersion_relation(
    k::ComplexF64, omega::Float64, gamma::Float64, h::Float64, par::Collection
)::ComplexF64
    F = par.Y * h^3 / 12(1 - par.nu^2)
    lhs = (F*k^4 + par.rhow * (par.g - par.rhoiw * h * omega^2) - im*omega*gamma) * k
    rhs = par.rhow * omega^2
    return lhs - rhs
end # function dispersion_relation

function get_cache(
    freqs::AbstractVector, h::T, gamma::T, abstol::T, par::Collection{T}
)::WavenumberCache{T} where T <: AbstractFloat
    index = iszero(gamma) ? 1 : 2
    cache = _wavenumber_ice_cache_ref[][index]::WavenumberCache{T}
    if hash((T, freqs, gamma, abstol, par)) != cache.key || h > cache.hmax + 1
        @warn "Wavenumber cache miss. Recomputing."
        cache = cache_wavenumber!(freqs, par, 1//10^4, max(10, h+1); abstol)[index]
    end # if ||
    return cache
end # function get_cache

function interpolate_wavenumber(h::AbstractFloat, cache::WavenumberCache) # -> Union{Nothing,Vector{Complex}}
    h > cache.hmax && ArgumentError("h is out of bounds for wavenumber cache.")
    col = floor(Int, h / cache.dh) + 1
    weight = h % cache.dh / cache.dh
    interp = (1 - weight) * cache.wavenumber[:,col]
    @. interp += weight * cache.wavenumber[:,col+1]
    return interp
end # function interpolate_wavenumber

function wavenumber_ice(
    omega::Float64, h::Float64, par::Collection, gamma::Float64=0.0;
    abstol::Float64=1e-10, # init::ComplexF64=omega^2/par.g + 0im
)::ComplexF64
    prob = NlinSol.NonlinearProblem{false}(
        (k, p) -> dispersion_relation(k, p.omega, p.gamma, p.h, p.par),
        omega^2/par.g + 0im, (; omega, gamma, h, par)
    )
    sol = NlinSol.solve(
        prob, NlinSol.NewtonRaphson(; autodiff=NlinSol.AutoFiniteDiff()); abstol
    )
    # (real(sol.u) < 0 || imag(sol.u) < 0 || abs(sol.resid) > 1) && abs(init) < 100  &&
    #     return wavenumber_ice(omega, h, par, gamma; init=10init) # try another initial guess
    stalledsol = sol.retcode === NlinSol.ReturnCode.Stalled && abs(sol.resid) < 10abstol
    NlinSol.SciMLBase.successful_retcode(sol) || # stalledsol ||
        @warn(
            "Nonlinear solver did not converge when solving for wavenumber. Result may be inaccurate.",
            sol.retcode, sol.resid, sol.u, omega, h
        )
    @isdebugging() && stalledsol && (
        isdefined(@__MODULE__, :_stalled_kice_sols) ?
            (global _stalled_kice_sols += 1) : (global _stalled_kice_sols = 1)
    )
    return sol.u
end # function wavenumber_ice

function wavenumber_ice(
    omegas::AbstractVector, h::T, par::Collection{T}, gamma::T=zero(T); abstol::T=T(1e-10)
)::Vector{Complex{T}} where T <: AbstractFloat
    cache = get_cache(omegas, h, gamma, abstol, par)
    return h < cache.hmax ?
        interpolate_wavenumber(h, cache) :
        wavenumber_ice.(omegas, h, Ref(par), gamma; abstol)
end # function wavenumber_ice

function cache_wavenumber!(
    freqs::AbstractVector, par::Collection{T}, dh::Real, hmax::Real; abstol::T=T(1e-10)
)::NTuple{2,WavenumberCache{T}} where T <: AbstractFloat
    hvec = Vector{T}(0:dh:hmax)
    tup = (
        WavenumberCache(
            hash((T, freqs, zero(T), abstol, par)), T(dh), T(hmax),
            wavenumber_ice.(freqs, hvec', Ref(par), zero(T); abstol)
        ),
        WavenumberCache(
            hash((T, freqs, par.Gamma, abstol, par)), T(dh), T(hmax),
            wavenumber_ice.(freqs, hvec', Ref(par), par.Gamma; abstol)
        )
    )
    _wavenumber_ice_cache_ref[] = tup
    return tup
end # function cache_wavenumber

function moment(S::Spectrum, n::Int; coeff::Vector=ones(length(S.freq)))::Float64
    int = Intgr.solve(
        Intgr.SampledIntegralProblem(@.(coeff * S.freq^n * S.density), S.freq),
        Intgr.SimpsonsRule()
    )
    Intgr.SciMLBase.successful_retcode(int) ||
        @warn "Integral did not converge when computing moment. Result may be inaccurate." int.retcode
    return int.u
end # function moment

moment_elevation(S::Spectrum, n::Int)::Float64 = moment(S, n)

moment_strain(S::Spectrum, n::Int, h::Float64, par::Collection)::Float64 = moment(
    S, n; coeff=real.(wavenumber_ice(S.freq, h, par, 0.0)).^4 * h^2/4
)

attenuation_coeff(::ViscousAttenuation, S::Spectrum, phi::Real, h::Real, par::Collection) = # -> Vector{Real}
    2phi * imag.(wavenumber_ice(S.freq, h, par, par.Gamma))

function attenuation_coeff(attenuation::EmpiricalAttenuation, S::Spectrum, phi::Real, _...) # -> Vector{Real}
    hash(S.freq) != attenuation._coeffcache[].first && (
        attenuation._coeffcache[] = hash(S.freq) => (@. attenuation.a / S.period^2 + attenuation.b / S.period^4)
    )
    return phi > 0 ? attenuation._coeffcache[].second : zeros(length(S.freq))
end # function attenuation_coeff

function attenuation_coeff(::DampedMassAttenuation, S::Spectrum, phi::Real, h::Real, par::Collection) # -> Vector{Real}
    smass = par.rhoiw * h
    damprate = par.Gamma / (par.rhow * sqrt(par.g))
    sigma = @. S.freq^2 / par.g
    km = @. sigma / (1 - phi * smass * sigma - 1im * phi * damprate * sqrt(sigma))
    return 2imag.(km)
end # function ice_attenuation


attenuate(S::Spectrum, l::Real, phialpha::Vector)::Spectrum =
    Spectrum(S.freq, S.period, @. S.density * exp(-phialpha * l))

wave_period(S::Spectrum)::Float64 = 2pi * sqrt(moment_elevation(S, 0) / moment_elevation(S, 2))

function wave_length(S::Spectrum, h::Float64, par::Collection)::Float64
    Tw = wave_period(S)
    kw = wavenumber_ice(2pi/Tw, h, par, 0.0)
    return 2pi / kw
end # function wave_length

wave_strain(S::Spectrum, h::Float64, par::Collection)::Float64 = 2sqrt(moment_strain(S, 0, h, par))

wave_height(S::Spectrum) = 4sqrt(moment_elevation(S, 0)) # -> Real

function fracture_distance(
    attenuation::AttenuationModel, S::Spectrum, h::Float64, phi::Float64, L::Float64, par::Collection
) # -> Real
    phialpha = attenuation_coeff(attenuation, S, phi, h, par)
    prob = NlinSol.IntervalNonlinearProblem(
        (l, p) -> wave_strain(attenuate(p.S, l, p.phialpha), p.h, p.par) - p.par.Ec,
        (0, L), (; S, phi, phialpha, h, par)
    )
    sol = NlinSol.solve(prob)
    NlinSol.SciMLBase.successful_retcode(sol) ||
        @warn(
            "Nonlinear solver did not converge when solving for fracture distance. Result may be inaccurate.",
            sol.retcode, sol.resid
        )
    return sol.u
end # function fracture_distance

function cell_mean(func::Function, spectrum::Spectrum, phi::Real, phialpha::Vector, L::Real) # -> Real
    prob = Intgr.IntegralProblem(
        (l, p) -> p.func(attenuate(p.spectrum, l, p.phialpha)),
        (0, L), (; func, spectrum, phialpha)
    )
    sol = Intgr.solve(prob, Intgr.QuadGKJL())
    Intgr.SciMLBase.successful_retcode(sol) ||
        @warn(
            "Integral did not converge when computing cell mean. Result may be inaccurate.",
            sol.retcode, sol.resid
        )
    return sol.u / L
end # function cell_mean

flexural_min(h::Real, par::Collection) = # -> Real
    1//2 * (pi^4 * par.Y * h^3 / (48par.rhow * par.g * (1-par.nu^2)))^(1//4)

# expectation of the trancated power law
expectation(dmn::Real, dmx::Real, gamma::Real) = # -> Real
    dmn < dmx ?
        gamma * dmn / (gamma - 1) * (1 - (dmn/dmx)^(gamma-1)) / (1 - (dmn/dmx)^gamma) : dmn

mean_size(
    spectrum::Spectrum, h::Real, phi::Real, L::Real, alpha1::Vector, par::Collection, Dbar::Real
) = cell_mean(
    sl -> min(expectation(flexural_min(h, par), 1/2 * wave_length(sl, h, par), par.gamma), Dbar),
    spectrum, phi, alpha1, L
)

# Physical grid length at a given index in metres
function grid_length(st::SpaceTime{F}, i::Int)::Float64 where F
    if i == 1 # first grid
        dtheta = 1/2 * (asin(st.x[1]) + asin(st.x[2]))
    elseif i == st.nx # last grid
        dtheta = pi/2 - 1/2 * (asin(st.x[st.nx-1]) + asin(st.x[st.nx]))
    else # middle grids
        dtheta = 1/2 * (asin(st.x[i+1]) - asin(st.x[i-1]))
    end
    return dtheta / (pi/2) * 1e7
end # function grid_length

updateD!(newD::Float64, xi::Int, vars::Collection{<:Vector}, l::Float64=1.0, L::Float64=1.0) = # -> Number
    vars.D[xi] = (l*newD + (L-l)*vars.D[xi]) / L # weighted average based on fracture distance

function Infrastructure.initialise(
    model::WIModel, st::SpaceTime, forcing::Forcing, par::Collection, init::Collection{<:Vector};
    solver::AbstractSolver, lastonly::Bool=true, spectrum::Spectrum
) # -> Tuple{Collection{<:Vector}, Solutions{F,V}, Solutions{F,V}}
    vars, sols, annusol = MIZEBM._initialise(model, st, forcing, par, init; solver, lastonly)
    sols.spectrum_ref[] = deepcopy(spectrum) # store spectrum in sols for later reference
    annusol.spectrum_ref[] = deepcopy(spectrum)
    cache_wavenumber!(spectrum.freq, par, 1//10^4, 10)
    return (vars, sols, annusol)
end # function Infrastructure.initialise

function Infrastructure.step!(
    wimodel::WIModel, t::Float64, f::Float64, vars::Collection{<:Vector}, st::SpaceTime, par::Collection;
    solver::AbstractSolver, spectrum::Spectrum
) # -> Collection{<:Vector}
    breakup = falses(st.nx) # track which cells are breaking
    vars.Hs = fill(wave_height(spectrum), st.nx) # !
    edgeinx = findfirst(>(0), vars.h)
    if !isnothing(edgeinx) # if there is any ice
        # attenuate spectrum
        spect = spectrum
        for xi in edgeinx:st.nx
            L = grid_length(st, xi)
            phialpha = attenuation_coeff(wimodel.attenuation, spect, vars.phi[xi], vars.h[xi], par)
            vars.Hs[xi] = wave_height(attenuate(spect, L/2, phialpha))
            atted_spect = attenuate(spect, L, phialpha)
            atted_strain = wave_strain(atted_spect, vars.h[xi], par)
            if atted_strain > par.Ec # full breakup
                dbar = mean_size(spect, vars.h[xi], vars.phi[xi], L, phialpha, par, vars.D[xi])
                updateD!(dbar, xi, vars)
                breakup[xi] = true
            elseif wave_strain(spect, vars.h[xi], par) > par.Ec # partial breakup
                l = fracture_distance(wimodel.attenuation, spect, vars.h[xi], vars.phi[xi], L, par)
                frontd = mean_size(spect, vars.h[xi], vars.phi[xi], l, phialpha, par, vars.D[xi])
                updateD!(frontd, xi, vars, l, L)
                breakup[xi] = true
            end # if >, else
            spect = atted_spect # update spectrum
        end # for xi
    end # if !
    Infrastructure.step!(MIZModel(), t, f, vars, st, par; solver, breakup) # thermodynamics
    return vars
end # function Infrastructure.step!

end # module WIMEBM
