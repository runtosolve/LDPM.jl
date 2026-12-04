# ---------------------------------------------------------------------------
# Explicit central-difference time integration
# ---------------------------------------------------------------------------

"""
    run!(model, tend; dt, callback=nothing, every=1, damping=0.0, pre=nothing)

Advance the model with the explicit central-difference scheme to time `tend`.

* `dt` — time step (default `0.8 × critical_timestep(model)`)
* `damping` — mass-proportional damping coefficient (1/s)
* `pre(model, t)` — called before the force evaluation of every step (e.g. to
  update `model.fext`)
* `callback(model)` — called every `every` steps after the state update

Velocities are stored at half steps; `model.reactions` holds the current
reaction of every registered constraint.
"""
function run!(model::LDPMModel, tend; dt = 0.8 * critical_timestep(model), callback = nothing,
              every = 1, damping = 0.0, pre = nothing)
    N = nnodes(model.mesh)
    nsteps = ceil(Int, (tend - model.t) / dt - 1e-9)
    for _ in 1:nsteps
        t = model.t
        pre === nothing || pre(model, t)
        compute_forces!(model; update_state = true)
        # accelerations
        @inbounds for i in 1:N
            a = model.f[i] / model.mass[i] - damping * model.v[i]
            αr = model.mom[i] ./ model.inertia[i] - damping * model.ω[i]
            model.v[i] += dt * a
            model.ω[i] += dt * αr
        end
        # prescribed velocities and reactions
        @inbounds for (ic, c) in enumerate(model.constraints)
            vp = c.velocity(t + dt / 2)
            R = 0.0
            for i in c.nodes
                if c.dof <= 3
                    vold = model.v[i][c.dof] - dt * (model.f[i][c.dof] / model.mass[i] - damping * model.v[i][c.dof])
                    model.v[i] = setindex(model.v[i], vp, c.dof)
                    R += model.mass[i] * (vp - vold) / dt - model.f[i][c.dof]
                else
                    q = c.dof - 3
                    ωold = model.ω[i][q] - dt * (model.mom[i][q] / model.inertia[i][q] - damping * model.ω[i][q])
                    model.ω[i] = setindex(model.ω[i], vp, q)
                    R += model.inertia[i][q] * (vp - ωold) / dt - model.mom[i][q]
                end
            end
            model.reactions[ic] = R
        end
        @inbounds for i in 1:N
            model.u[i] += dt * model.v[i]
            model.θ[i] += dt * model.ω[i]
        end
        model.t += dt
        model.step += 1
        if callback !== nothing && model.step % every == 0
            callback(model)
        end
    end
    return model
end
