####################################################################################################
# Compute time related quantities
####################################################################################################

#################
# Base functions
#################

"""
    computeKineticEnergy(
        masses::Vector{<:Unitful.Mass},
        velocities::Matrix{<:Unitful.Velocity},
    )::Vector{<:Unitful.Energy}

Compute the kinetic energy.

# Arguments

  - `masses::Vector{<:Unitful.Mass}`: Mass of every cell/particle.
  - `velocities::Matrix{<:Unitful.Velocity}`: Velocities of the cells/particles. Each column is a cell/particle and each row a dimension.

# Returns

  - The kinetic energy of each cell/particle.
"""
function computeKineticEnergy(
    masses::Vector{<:Unitful.Mass},
    velocities::Matrix{<:Unitful.Velocity},
)::Vector{<:Unitful.Energy}

    if any(isempty, [masses, velocities])
        (
            LOGGING[] &&
            @warn("computeKineticEnergy: There is missing data, so I will return an \
            empty array")
        )
        return Unitful.Energy[]
    end

    return [0.5 * mass * sum(vel .* vel) for (mass, vel) in zip(masses, eachcol(velocities))]

end

"""
    computePotentialEnergy(
        masses::Vector{<:Unitful.Mass},
        potential::Vector{<:SpecificEnergy},
    )::Vector{<:Unitful.Energy}

Compute the gravitational potencial energy.

# Arguments

  - `masses::Vector{<:Unitful.Mass}`: Mass of every cell/particle.
  - `potential::Vector{<:SpecificEnergy}`: Specific potential energy of every cell/particle.

# Returns

  - The gravitational potencial energy of each cell/particle.
"""
function computePotentialEnergy(
    masses::Vector{<:Unitful.Mass},
    potential::Vector{<:SpecificEnergy},
)::Vector{<:Unitful.Energy}

    if any(isempty, [potential, masses])
        (
            LOGGING[] &&
            @warn("computePotentialEnergy: There is missing data, so I will return an empty array")
        )
        return Unitful.Energy[]
    end

    return potential .* masses

end

"""
    computeTemperature(
        internal_energy::Vector{<:SpecificEnergy},
        electron_fraction::Vector{Float32},
    )::Vector{<:Unitful.Temperature}

Compute the gas temperature.

# Arguments

  - `internal_energy::Vector{<:SpecificEnergy}`: Specific internal energy of every gas cell.
  - `electron_fraction::Vector{Float32}`: Number fraction of electrons in every gas cell.

# Returns

  - The temperature of each gas cell.
"""
function computeTemperature(
    internal_energy::Vector{<:SpecificEnergy},
    electron_fraction::Vector{Float32},
)::Vector{<:Unitful.Temperature}

    # xH := mass_fraction_of_hydrogen
    xH = HYDROGEN_MASSFRAC[]

    # yHe := number_of_helium_atoms / number_of_hydrogen_atoms
    # Take the mass fraction of metals as negligible
    yHe = (1.0 - xH) / (4.0 * xH)

    # electron_fraction := number_of_electrons / number_of_hydrogen_atoms
    # μ := total_mass / (total_number_of_particles * proton_mass)
    #   ≈ number_of_protons / total_number_of_particles
    # For the total mass, take the mass of electrons as negligible
    μ = @. (1.0 + 4.0 * yHe) / (1.0 + yHe + electron_fraction)

    # T = (adiabatic_index - 1) * internal_energy_per_unit_mass *
    #     (total_mass / total_number_of_particles) / boltzmann_constant
    return @. (GAMMA[] - 1.0) * internal_energy * μ * Unitful.mp / Unitful.k

end

"""
    computeTemperatureSF(
        internal_energy::Vector{<:SpecificEnergy},
        cold_fraction::Vector{<:Real};
        <keyword arguments>
    )::Vector{<:Unitful.Temperature}

Compute the temperature of star-forming gas, using the two-phase model of Springel et al. (2003).

The stored internal energy is the effective one, u_eff = (1 - x) * u_hot + x * u_c, where x is the
cold mass fraction, u_c is the specific energy of the cold clouds (neutral gas at `T_COLD_CLOUDS`),
and u_hot is the specific energy of the hot phase (taken as fully ionized). Given x, the hot phase
holds the energy left after the cold clouds take theirs, (1 - x) * u_hot = u_eff - x * u_c.

# Arguments

  - `internal_energy::Vector{<:SpecificEnergy}`: Effective specific internal energy of every gas cell.
  - `cold_fraction::Vector{<:Real}`: Mass fraction of cold clouds in every gas cell.
  - `sf_model::Symbol=:mass_weighted`: Which temperature to return. The options are:

      + `:mass_weighted` -> Mass-weighted mean temperature of the two phases, x * T_c + (1 - x) * T_hot.
      + `:cold`          -> Temperature of the cold clouds, T_c.
      + `:hot`           -> Temperature of the hot phase, T_hot (NaN if x = 1).

# Returns

  - The temperature of each gas cell.

# References

V. Springel et al. (2003). *Cosmological smoothed particle hydrodynamics simulations: a hybrid multiphase model for star formation*. Monthly Notices of the Royal Astronomical Society, **339(2)**, 289–311. [doi:10.1046/j.1365-8711.2003.06206.x](https://doi.org/10.1046/j.1365-8711.2003.06206.x)
"""
function computeTemperatureSF(
    internal_energy::Vector{<:SpecificEnergy},
    cold_fraction::Vector{<:Real};
    sf_model::Symbol=:mass_weighted,
)::Vector{<:Unitful.Temperature}

    xH = HYDROGEN_MASSFRAC[]
    γ  = GAMMA[]

    # Mean molecular weights of fully neutral and fully ionized gas
    # (the same ones AREPO uses for the cold clouds and the supernova energy)
    μ_neutral = 4.0 / (1.0 + 3.0 * xH)
    μ_ionized = 4.0 / (8.0 - 5.0 * (1.0 - xH))

    # Specific energy of the cold clouds
    u_c = Unitful.k * T_COLD_CLOUDS / ((γ - 1.0) * μ_neutral * Unitful.mp)

    x = clamp.(cold_fraction, 0.0, 1.0)

    # Energy of the hot phase per unit total mass, (1 - x) * u_hot
    # Clipped at 0 in case a cell is slightly below the effective equation of state
    hot_energy = @. max(internal_energy - x * u_c, zero(u_c))

    if sf_model == :mass_weighted

        # x * T_c + (1 - x) * T_hot, with T_hot = (γ - 1) * μ_ionized * mp * u_hot / k
        T = @. x * T_COLD_CLOUDS + (γ - 1.0) * μ_ionized * Unitful.mp * hot_energy / Unitful.k

        return uconvert.(u"K", T)

    elseif sf_model == :cold

        return fill(uconvert(u"K", T_COLD_CLOUDS), length(x))

    elseif sf_model == :hot

        T_hot = @. uconvert(u"K", (γ - 1.0) * μ_ionized * Unitful.mp * hot_energy / ((1.0 - x) * Unitful.k))

        # Without hot phase (x = 1), its temperature is undefined
        return ifelse.(x .< 1.0, T_hot, NaN * u"K")

    else

        throw(ArgumentError("computeTemperatureSF: `sf_model` can only be :mass_weighted, :cold, \
        or :hot, but I got :$(sf_model)"))

    end

end

###################
# Derive functions
###################

"""
    computeKineticEnergy(
        data_dict::Dict,
        component::Symbol;
        <keyword arguments>
    )::Vector{<:Unitful.Energy}

Compute the kinetic energy.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:stellar, :dark_matter, :black_hole, :gas]
          * `component` => ["VEL ", "MASS"]
      + If `component` == :Z_stellar
          * `:stellar` => ["VEL ", "MASS", "GZ2 "]
      + If `component` == :dust_stellar
          * `:stellar` => ["VEL ", "MASS", "GDZ2"]
      + If `component` ∈ [:hydrogen, :helium]
          * `:gas` => ["VEL ", "MASS"]
      + If `component` == :Z_gas
          * `:gas` => ["VEL ", "MASS", "GZ  "]
      + If `component` == :dust_gas
          * `:gas` => ["VEL ", "MASS", "GDZ "]
      + If `component` ∈ [:ionized, :neutral]
          * `:gas` => ["VEL ", "MASS", "NH  ", "NHP "]
      + If `component` ∈ [:br_atomic, :br_molecular]
          * `:gas` => ["VEL ", "MASS", "NH  ", "NHP ", "PRES"]
      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral, :ode_cold]
          * `:gas` => ["VEL ", "MASS", "NH  ", "NHP ", "FRAC", "RHO ", "GZ  ", "GDZ "]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]
          * `:gas` => ["VEL ", "MASS", "FRAC", "RHO "]
  - `component::Symbol`: Target component. It can only be one of the elements of [`COMPONENTS`](@ref).
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The kinetic energy of each cell/particle.
"""
function computeKineticEnergy(
    data_dict::Dict,
    component::Symbol;
    ic_gen::Function=initialConditionFunction,
)::Vector{<:Unitful.Energy}

    if component ∉ keys(COMPONENTS)
        throw(ArgumentError("computeKineticEnergy: `component` can only be one of the elements \
        of `COMPONENTS` (see `./src/globals/globals.jl`), but I got :$(component)"))
    end

    if component ∈ (:stellar, :dark_matter, :gas, :black_hole)
        type = component
    elseif component ∈ (:Z_stellar, :dust_stellar)
        type = :stellar
    else
        type = :gas
    end

    masses     = computeMass(data_dict, component; ic_gen)
    velocities = data_dict[type]["VEL "]

    return computeKineticEnergy(masses, velocities)

end

"""
    computePotentialEnergy(
        data_dict::Dict,
        component::Symbol;
        <keyword arguments>
    )::Vector{<:Unitful.Energy}

Compute the gravitational potencial energy.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:stellar, :dark_matter, :black_hole, :gas]
          * `component` => ["POT ", "MASS"]
      + If `component` == :Z_stellar
          * `:stellar` => ["POT ", "MASS", "GZ2 "]
      + If `component` == :dust_stellar
          * `:stellar` => ["POT ", "MASS", "GDZ2"]
      + If `component` ∈ [:hydrogen, :helium]
          * `:gas` => ["POT ", "MASS"]
      + If `component` == :Z_gas
          * `:gas` => ["POT ", "MASS", "GZ  "]
      + If `component` == :dust_gas
          * `:gas` => ["POT ", "MASS", "GDZ "]
      + If `component` ∈ [:ionized, :neutral]
          * `:gas` => ["POT ", "MASS", "NH  ", "NHP "]
      + If `component` ∈ [:br_atomic, :br_molecular]
          * `:gas` => ["POT ", "MASS", "NH  ", "NHP ", "PRES"]
      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral, :ode_cold]
          * `:gas` => ["POT ", "MASS", "NH  ", "NHP ", "FRAC", "RHO ", "GZ  ", "GDZ "]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]
          * `:gas` => ["POT ", "MASS", "FRAC", "RHO "]
  - `component::Symbol`: Target component. It can only be one of the elements of [`COMPONENTS`](@ref).
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The gravitational potencial energy of each cell/particle.
"""
function computePotentialEnergy(
    data_dict::Dict,
    component::Symbol;
    ic_gen::Function=initialConditionFunction,
)::Vector{<:Unitful.Energy}

    if component ∉ keys(COMPONENTS)
        throw(ArgumentError("computePotentialEnergy: `component` can only be one of the elements \
        of `COMPONENTS` (see `./src/globals/globals.jl`), but I got :$(component)"))
    end

    if component ∈ (:stellar, :dark_matter, :gas, :black_hole)
        type = component
    elseif component ∈ (:Z_stellar, :dust_stellar)
        type = :stellar
    else
        type = :gas
    end

    masses    = computeMass(data_dict, component; ic_gen)
    potential = data_dict[type]["POT "]

    return computePotentialEnergy(masses, potential)


end

"""
    computeTotalEnergy(
        data_dict::Dict,
        component::Symbol;
        <keyword arguments>
    )::Vector{<:Unitful.Energy}

Compute the total energy (kinetic + potential).

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:stellar, :dark_matter, :black_hole, :gas]
          * `component` => ["VEL ", "POT ", "MASS"]
      + If `component` == :Z_stellar
          * `:stellar` => ["VEL ", "POT ", "MASS", "GZ2 "]
      + If `component` == :dust_stellar
          * `:stellar` => ["VEL ", "POT ", "MASS", "GDZ2"]
      + If `component` ∈ [:hydrogen, :helium]
          * `:gas` => ["VEL ", "POT ", "MASS"]
      + If `component` == :Z_gas
          * `:gas` => ["VEL ", "POT ", "MASS", "GZ  "]
      + If `component` == :dust_gas
          * `:gas` => ["VEL ", "POT ", "MASS", "GDZ "]
      + If `component` ∈ [:ionized, :neutral]
          * `:gas` => ["VEL ", "POT ", "MASS", "NH  ", "NHP "]
      + If `component` ∈ [:br_atomic, :br_molecular]
          * `:gas` => ["VEL ", "POT ", "MASS", "NH  ", "NHP ", "PRES"]
      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral, :ode_cold]
          * `:gas` => ["VEL ", "POT ", "MASS", "NH  ", "NHP ", "FRAC", "RHO ", "GZ  ", "GDZ "]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]
          * `:gas` => ["VEL ", "POT ", "MASS", "FRAC", "RHO "]
  - `component::Symbol`: Target component. It can only be one of the elements of [`COMPONENTS`](@ref).
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The total energy of each cell/particle.
"""
function computeTotalEnergy(
    data_dict::Dict,
    component::Symbol;
    ic_gen::Function=initialConditionFunction,
)::Vector{<:Unitful.Energy}

    Ep = computePotentialEnergy(data_dict, component; ic_gen)
    Ek = computeKineticEnergy(data_dict, component; ic_gen)

    if any(isempty, [Ek, Ep])

        LOGGING[] && @warn("computeTotalEnergy: There is missing, so I will return an empty array")

        return Unitful.Energy[]

    end

    return Ek .+ Ep

end
