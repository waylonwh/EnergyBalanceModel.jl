module MIZEBM # EnergyBalanceModel.

using ..Infrastructure, ..Utilities

import LinearAlgebra as LA
import SparseArrays as SA
import NonlinearSolve as NlinSol

abstract type Surface end
struct Ice <: Surface end
struct Water <: Surface end

# solar radiation absorbed on ice and water
solar(x::Vector, t::Float64, ::Ice, par::Collection) = # -> Vector
    @. par.ai * (par.S0 - par.S1 * x * cos(2pi * t) - par.S2 * x^2)
solar(x::Vector, t::Float64, ::Water, par::Collection) = # -> Vector
    @. (par.a0 - par.a2 * x^2) * (par.S0 - par.S1 * x * cos(2pi * t) - par.S2 * x^2)

# phi-weighted average
weighted_avg(vi::Vector, vw::Vector, phi::Vector) = @. vi*phi + (1-phi)vw # -> Vector

# OLR
toaolr(Ti::Vector, Tw::Vector, phi::Vector, par::Collection) = # -> Vector
    -par.A .- par.B * (weighted_avg(Ti, Tw, phi) .- par.Tm)
olrDelta(Ti::Vector, Tw::Vector, par::Collection) = @. par.cDelta * (Tw - Ti) # -> Vector

olr(Ti::Vector, Tw::Vector, phi::Vector, ::Ice, par::Collection) =
    toaolr(Ti, Tw, phi, par) .+ (1 .- phi) .* olrDelta(Ti, Tw, par)
olr(Ti::Vector, Tw::Vector, phi::Vector, ::Water, par::Collection) =
    toaolr(Ti, Tw, phi, par) .- phi .* olrDelta(Ti, Tw, par)

# temperatures
water_temp(Ew::Vector, par::Collection) = @. par.Tm + Ew / par.cw # -> Vector
ice_temp(T0::Vector, par::Collection) = min.(T0, par.Tm) # -> Vector

# ghost layer scheme
function stepTg!(
    t::Real, Tg::Vector, h::Vector, T0::Vector, Tw::Vector, phi::Vector, f::Real,
    st::SpaceTime, par::Collection, cg::Real, tau::Real
) # -> Vector
    frez = @. (T0<par.Tm) & (h>0)
    watr = .~frez
    diagphi = SA.spdiagm(phi)
    invM = SA.spdiagm(inv.(phi * (par.B + cg/tau) .+ (1 .- phi) * par.cDelta .+ par.k./h))
    Tg .= (
            (1+st.dt/tau)LA.I
            - st.dt*par.D/cg * get_diffop(st)
            - (st.dt*cg/tau^2 * diagphi * invM)SA.spdiagm(frez)
        ) \ (
            Tg
            + st.dt/tau * (
                (LA.I-diagphi)Tw
                + (
                    diagphi * (
                        par.Tm * (par.B*LA.I + par.k*LA.I * SA.spdiagm(inv.(h)))
                        - (par.B + cg/tau - par.cDelta) * (LA.I-diagphi)SA.spdiagm(Tw)
                        + SA.spdiagm(solar(st.x, t, Ice(), par)) - par.A*LA.I + f*LA.I
                    ) * invM
                )frez
                + par.Tm * diagphi*watr
            )
        )
    return Tg
end # function stepTg!

function solveT0(
    solver::GhostLayerSolver, x::Vector, t::Float64, h::Vector, Tg::Vector, Tw::Vector,
    phi::Vector, f::Real, par::Collection
) # -> Vector
    return @. (
        $(solar(x, t, Ice(), par)) - par.A + f - (1-phi)Tw * (par.B + solver.cg/solver.tau - par.cDelta)
        + par.Tm * (par.B + par.k/h) + solver.cg/solver.tau * Tg
    ) / (phi * (par.B + solver.cg/solver.tau) + (1-phi)*par.cDelta + par.k/h)
end # function solveT0

# nonlinear scheme
function T0eq(
    T0::Vector, x::Vector, t::Real, h::Vector, Tw::Vector, phi::Vector, f::Real,
    diffop::AbstractMatrix, par::Collection
) # -> Vector
    T = weighted_avg(ice_temp(T0, par), Tw, phi)
    vec = @. par.k * (par.Tm - T0) / h # SCM
    vec .+= solar(x, t, Ice(), par) # solar on ice
    vec .+= olr(ice_temp(T0, par), Tw, phi, Ice(), par)
    vec .+= par.D * diffop * T # diffusion
    vec .+= f # forcing
    return vec
end # function T0eq

function solveT0(
    ::NonlinearSolver, guess::Vector, x::Vector, t::Real, h::Vector, Tw::Vector,
    phi::Vector, diffop::AbstractMatrix, f::Real, par::Collection;
    abstol::AbstractFloat=1e-10
) # -> Vector
    hp = replace(h, 0.0=>par.hmin) # avoid division by zero where there is no ice
    init = replace(guess, NaN=>par.Tm) # NaNs cannot be used as an initial guess
    prob = NlinSol.NonlinearProblem{false}(
        (T0, p) -> T0eq(T0, p.x, p.t, p.hp, p.Tw, p.phi, p.f, p.diffop, p.par),
        init, (; x, t, hp, Tw, phi, f, diffop, par)
    )
    sol = NlinSol.solve(prob, NlinSol.NewtonRaphson(); abstol)
    NlinSol.SciMLBase.successful_retcode(sol) ||
        @warn(
            "Nonlinear solver did not converge when solving for surface temperature. Result may be inaccurate.",
            sol.retcode, sol.resid, sol.u
        )
    return sol.u
end # function solveT0

# active set scheme
function solveT0(
    ::ActiveSetSolver, t::Real, vars::Collection, Flat::Vector, Fbot::Vector, st::SpaceTime,
    f::Real, par::Collection
) # -> Tuple{Vector,Vector}
    # constants
    qi = solar(st.x, t, Ice(), par) .- par.A .+ f # ice surface invariant flux
    qw = solar(st.x, t, Water(), par) .- par.A .+ f # water surface invariant flux
    qlb = @. Flat + vars.phi*Fbot
    cdeno = @. par.cw + st.dt * par.cDelta * (1-vars.phi)
    Ri = @. vars.phi * vars.h / (par.k + par.cDelta * vars.h)
    Rw = @. st.dt * (1-vars.phi)^2 / cdeno
    C = @. (1-vars.phi) * (vars.Ew - st.dt * qlb) / cdeno
    diffop = get_diffop(st) # diffusion operator
    ice = @. !iszero(vars.phi) # ice set
    T0func(T::Vector) = @.(
        par.Tm + vars.h / (par.k + par.cDelta*vars.h) * (qi - (par.B-par.cDelta) * (T-par.Tm) + par.D * $(diffop*T))
    ) # -> Vector
    # open water and melting ice
    denow = @. 1 + (par.B-par.cDelta) * Rw # open water coefficient denominator
    rwnum = @. Rw * (qw+par.Fb) + C # shared numerator for r
    sw = @. Rw / denow # open water diffusion coefficient
    rw = rwnum ./ denow # open water right-hand side
    # freezing ice
    denof = @. 1 + (par.B-par.cDelta) * (Ri+Rw) # freezing ice coefficient denominator
    sf = @. (Ri+Rw) / denof # freezing ice diffusion coefficient
    rf = @. (Ri*qi + rwnum) / denof # freezing ice right-hand side
    # iterate to steady melting set
    T0 = copy(get(vars, :T0, @. par.Tm + (vars.Ei + vars.Ew) / par.cw)) # for initial guess of the melting set
    nextmelt = @. T0>=par.Tm && ice # initial guess of the active set
    local T
    for _ in 1:(st.nx+2)
        melting = copy(nextmelt)
        # construct sets
        s = @. sf * !melting + sw * melting # diffusion coefficient
        r = @. rf * !melting + rw * melting # right-hand side
        # solve for T and T0
        T = (LA.I - par.D * SA.spdiagm(s) * diffop) \ (par.Tm .+ r)
        T0 .= T0func(T)
        # check
        @. nextmelt = T0>=par.Tm && ice # update melting set
        nextmelt == melting && break # while true; if melting set is steady
    end # for _
    Tw = @.(
        par.Tm
        + (
            vars.Ew - st.dt * qlb +
            st.dt * (1-vars.phi) * (
                qw + par.Fb - (par.B-par.cDelta) * (T-par.Tm) + par.D * $(diffop*T)
            )
        ) / cdeno
    ) # Tw
    return (T0, T, Tw)
end # function solveT0

# lateral melt rate
wlat(Tw::Vector, par::Collection) = @. par.m1 * (Tw - par.Tm)^par.m2 # -> Vector

# concentration
function concentration(Ei::Vector, h::Vector, par::Collection) # -> Vector
    phi = @. -Ei / (par.Lf * h)
    zeroref!(phi, h)
    replace!(p -> p>1.0 ? 1.0 : p, phi) # correct concentration
    # phi = @. Float64(Ei<0) # reproducing WE15
end # function concentration

# floe number
function num(D::Vector, phi::Vector, par::Collection) # -> Vector
    n = @. phi / (par.alpha * D^2)
    zeroref!(n, D)
    return n
end # function num

# lead region area
function area_lead(D::Vector, phi::Vector, n::Vector, par::Collection) # -> Vector
    ring = @. par.alpha * n * ((D + 2par.rl)^2 - D^2)
    return min.(ring, 1 .- phi)
end # function area_lead

# fluxes
vert_flux(
    solver::GhostLayerSolver, t::Float64, surface::Surface, Ti::Vector, Tw::Vector,
    phi::Vector, f::Real, st::SpaceTime, par::Collection, Tg::Vector
) = # -> Vector
    solar(st.x, t, surface, par) .+ olr(Ti, Tw, phi, surface, par) .+
    solver.cg/solver.tau * (Tg-weighted_avg(Ti, Tw, phi)) .+ par.Fb .+ f

vert_flux(
    ::Union{ActiveSetSolver,NonlinearSolver}, t::Float64, surface::Surface, Ti::Vector,
    Tw::Vector, phi::Vector, f::Real, st::SpaceTime, par::Collection, _
) = # -> Vector
    solar(st.x, t, surface, par) .+ olr(Ti, Tw, phi, surface, par) .+
    par.D * get_diffop(st) * weighted_avg(Ti, Tw, phi) .+ par.Fb .+ f

function lat_flux(h::Vector, D::Vector, Tw::Vector, phi::Vector, par::Collection) # -> Vector
    Flat = @. phi * h * par.Lf * $(wlat(Tw, par)) * pi / (par.alpha*D)
    zeroref!(Flat, D)
    return Flat
end # function lat_flux

bot_flux(Tw::Vector, par::Collection) = par.rhow * par.cp * par.ch * par.u0 * (Tw .- par.Tm)

function redistributeE(rEi::Vector, rEw::Vector) # -> NTuple{4,Vector}
    cEi = clamp.(rEi, -Inf, 0)
    cEw = clamp.(rEw, 0, Inf)
    psiEidt = rEi .- cEi # +
    psiEwdt = rEw .- cEw # -
    Ei = cEi .+ psiEwdt # -
    Ew = cEw .+ psiEidt # +
    return (Ei, Ew, psiEidt, psiEwdt)
end # function redistributeE

# redistribution functions
function split_psiEw(psiEw::Vector, phi::Vector, Al::Vector) # -> Tuple{Vector,Vector}
    Ql = @. Al / (1-phi) * psiEw
    condset!(Ql, 0.0, isone, phi) # fix rounding errors
    Qp = psiEw - Ql
    return (Ql, Qp)
end # function split_psiEw

dphip(Qp::Vector, par::Collection) = # -> Vector
    @. -Qp / (par.Lf * par.hmin) # change rate of φ due to pancakes

function average(f::Vector, fn::Float64, n::Vector, dn::Vector) # -> Vector
    total = n .+ dn
    avgd = @. (n*f + dn*fn) / total
    zeroref!(avgd, total)
    # return f # reproducing WE15
    return avgd
end # function average

# differential equations
Ei_t(phi::Vector, Fvi::Vector, Flat::Vector, Fbot::Vector) = @. phi * Fvi + Flat + phi * Fbot # -> Vector
Ew_t(phi::Vector, Fvw::Vector, Flat::Vector, Fbot::Vector) = @. (1-phi)Fvw - Flat - phi * Fbot # -> Vector
h_t(Fvi::Vector, Fbot::Vector, par::Collection) = -1/par.Lf * (Fvi + Fbot) # -> Vector

function D_t(
    h::Vector, D::Vector, Ti::Vector, Tw::Vector, phi::Vector, Ql::Vector, par::Collection;
    breakup::BitArray
) # -> Vector
    lat_melt = -pi / 2par.alpha * wlat(Tw, par)
    lat_grow = @. -D / (2 * par.Lf * h * phi) * Ql
    weld = @. par.kappa * par.alpha / 4 * phi * D^3
    zeroref!(lat_grow, h)
    kappa0 = @. breakup || Ti>=par.Tm # effective welding rate to be zero
    weld[kappa0] .= 0.0
    return @. lat_melt + lat_grow + weld
end # function D_t

forward_euler(var::Vector, grad::Vector, dt::Float64) = @. var + grad*dt # -> Vector

function step_temperature!(
    solver::GhostLayerSolver, vars::Collection{<:Vector}, t::Real, st::SpaceTime, f::Real,
    par::Collection, _args...; initstep::Bool=false
) # -> Vector
    initstep || (
        vars.Tg = stepTg!(
            t, vars.Tg, vars.h, vars.T0, vars.Tw, vars.phi, f, st, par, solver.cg, solver.tau
        )
    ) #|| # !
    vars.T0 = solveT0(solver, st.x, t, vars.h, vars.Tg, vars.Tw, vars.phi, f, par) # !
    vars.Ti = ice_temp(vars.T0, par) # !
    vars.T = weighted_avg(replace(vars.Ti, NaN=>0.0), vars.Tw, vars.phi) # !
    return vars.T
end # function specialised_step!

function step_temperature!(
    solver::NonlinearSolver, vars::Collection{<:Vector}, t::Real, st::SpaceTime, f::Real,
    par::Collection, _args...; _...
) # -> Vector
    vars.T0 = solveT0(
        solver, get(vars, :T0, fill(par.Tm, st.nx)),
        st.x, t, vars.h, vars.Tw, vars.phi, get_diffop(st), f, par;
        solver.abstol
    ) # solveT0 # !
    vars.Ti = ice_temp(vars.T0, par) # !
    vars.T = weighted_avg(replace(vars.Ti, NaN=>0.0), vars.Tw, vars.phi) # !
    return vars.T
end # function step_temperature!

function step_temperature!(
    solver::ActiveSetSolver, vars::Collection{<:Vector}, t::Real, st::SpaceTime, f::Real,
    par::Collection, Flat::Vector, Fbot::Vector; _...
)
    vars.T0, vars.T, vars.nextTw = solveT0(solver, t, vars, Flat, Fbot, st, f, par) # !
    vars.Ti = ice_temp(vars.T0, par) # !
    return vars.T
end # function step_temperature!

# common template of initialise function for MIZModel and WIModel
function _initialise(
    model::Union{MIZModel,WIModel}, st::SpaceTime, forcing::Forcing, par::Collection, init::Collection{<:Vector};
    solver::AbstractSolver, lastonly::Bool
) # -> Tuple{Collection{<:Vector}, Solutions{F,V}, Solutions{F,V}}
    # create storages
    solvars = Set{Symbol}((:Ei, :Ew, :D, :h, :E, :Ti, :Tw, :T, :phi, :n))
    model isa WIModel && push!(solvars, :Hs) # add wave height for WIModel
    vars, sols, annusol = create_storages(model, solvars, st, forcing, par, init; solver, lastonly)
    # diagnostic variables read by the first step!, on the same timestep as Ei, Ew, h and D
    vars.phi = concentration(vars.Ei, vars.h, par)
    vars.Tw = water_temp(vars.Ew, par)
    vars.Flat = lat_flux(vars.h, vars.D, vars.Tw, vars.phi, par)
    vars.Fbot = bot_flux(vars.Tw, par)
    step_temperature!(
        solver, vars, st.T[1], st, forcing(st.T[1]), par, vars.Flat, vars.Fbot; initstep=true
    ) # step T0 Ti T
    # non-GhostLayerSolver compatibility
    solver isa GhostLayerSolver || haskey(vars, :Tg) || (vars.Tg = fill(NaN, st.nx)) # !
    return (vars, sols, annusol)
end # function _initialise

Infrastructure.initialise(
    model::MIZModel, st::SpaceTime, forcing::Forcing, par::Collection, init::Collection{<:Vector};
    solver::AbstractSolver, lastonly::Bool, _...
) = _initialise(model, st, forcing, par, init; solver, lastonly)
    # -> Tuple{Collection{<:Vector}, Solutions{F,V}, Solutions{F,V}}

function Infrastructure.step!(
    ::MIZModel, t::Float64, f::Float64, vars::Collection{<:Vector}, st::SpaceTime, par::Collection;
    solver::AbstractSolver, breakup::BitArray=falses(st.nx), _...
) # -> Collection{<:Vector}
    # prepare for the step
    vars.n = num(vars.D, vars.phi, par) # refresh in case D was changed by wave breakup
    sanTi = replace(vars.Ti, NaN=>par.Tm) # eliminate NaNs for calculations
    Tw = solver isa ActiveSetSolver ? vars.nextTw : vars.Tw # use advanced Tw for ActiveSetSolver
    # calculate fluxes
    Fvi = vert_flux(solver, t, Ice(), sanTi, Tw, vars.phi, f, st, par, vars.Tg)
    Fvw = vert_flux(solver, t, Water(), sanTi, Tw, vars.phi, f, st, par, vars.Tg)
    # update enthalpy
    rEi = forward_euler(vars.Ei, Ei_t(vars.phi, Fvi, vars.Flat, vars.Fbot), st.dt)
    rEw = forward_euler(vars.Ew, Ew_t(vars.phi, Fvw, vars.Flat, vars.Fbot), st.dt)
    Ei, Ew, _, psiEwdt = redistributeE(rEi, rEw)
    vars.Ei = Ei # !
    vars.Ew = Ew # !
    vars.E = vars.Ei + vars.Ew # !
    # update floe size and thickness
    Al = area_lead(vars.D, vars.phi, vars.n, par)
    Ql, Qp = split_psiEw(psiEwdt/st.dt, vars.phi, Al)
    phip = st.dt * dphip(Qp, par)
    lasth = vars.h # save for D
    vars.h = forward_euler(
        average(vars.h, par.hmin, vars.phi, phip), # new pancakes
        h_t(Fvi, vars.Fbot, par),
        st.dt
    ) # !
    vars.D = forward_euler(
        average(vars.D, par.Dmin, vars.phi, phip), # new pancakes
        D_t(lasth, vars.D, sanTi, vars.Tw, vars.phi, Ql, par; breakup),
        st.dt
    ) # !
    clamp!(vars.h, 0, Inf) # avoid overshooting to negative thickness
    zeroref!(vars.h, vars.Ei) # restrict non-existence
    clamp!(vars.D, 0, par.Dmax)
    zeroref!(vars.D, vars.Ei) # restrict non-existence
    # advance the diagnostic variables
    vars.phi = concentration(vars.Ei, vars.h, par) # !
    vars.Tw = water_temp(vars.Ew, par) # !
    # step the surface temperature; time step n+1 start point
    vars.Flat = lat_flux(vars.h, vars.D, vars.Tw, vars.phi, par)
    vars.Fbot = bot_flux(vars.Tw, par)
    step_temperature!(solver, vars, t+st.dt, st, f, par, vars.Flat, vars.Fbot) # ! step T0, Ti, T
    # set NaNs to no existence
    condset!(vars.Ti, NaN, iszero, vars.Ei)
    return vars
end # function Infrastructure.step!

end # module MIZEBM
