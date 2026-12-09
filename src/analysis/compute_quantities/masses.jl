####################################################################################################
# Compute mass related quantities
####################################################################################################

################
# Base function
################

@doc raw"""
    computeClumpingFactor(density::Vector{<:Number})::Float64

Compute the clumping factor,

```math
C_\rho = \frac{\langle \rho^2 \rangle}{\langle \rho \rangle^2} \, .
```

# Arguments

  - `density::Vector{<:Number}`: The density of the cells/particles.

# Returns

  - The clumping factor.
"""
function computeClumpingFactor(density::Vector{<:Number})::Float64

    if isempty(density)

        LOGGING[] && @warn("computeClumpingFactor: `density` is empty, so I will return NaN")

        return NaN

    end

    μ, var = mean_and_var(density)

    return 1.0 + uconvert(Unitful.NoUnits, var / μ^2)

end

@doc raw"""
    computeEfficiencyFF(
        densities::Vector{<:Unitful.Density},
        masses::Vector{<:Unitful.Mass},
        sfrs::Vector{<:Unitful.MassFlow},
    )::Vector{Float64}

Compute the star formation efficiency per free-fall time, according to the definition in eq. 1 of Krumholz et al. (2012),

```math
\epsilon_\mathrm{ff} = \frac{t_\mathrm{ff}}{t_\mathrm{dep}} \, .
```
where

```math
t_\mathrm{ff} = \sqrt{\frac{3 \, \pi}{32 \, G \, \rho}} \, ,
```
is the free-fall time, and

```math
t_\mathrm{dep} = \frac{M}{\dot{M}_\star} \, ,
```
is the depletion time. $M$ and $\rho$ are the mass and density of the target gas phase, and $\dot{M}_\star$ is the SFR.

!!! note

    For densities below the star formation threshold (see `THRESHOLD_DENSITY` in `./src/globals/globals.jl`), I will return NaN, since the star formation rate is not well defined in those cases.

# Arguments

  - `densities::Vector{<:Unitful.Density}`: Densities of the cells.
  - `masses::Vector{<:Unitful.Mass}`: Masses of the cells.
  - `sfrs::Vector{<:Unitful.MassFlow}`: The SFR associated to each cell.

# Returns

  - The star formation efficiency per free-fall time.

# References

M. R. Krumholz et al. (2012). *A UNIVERSAL, LOCAL STAR FORMATION LAW IN GALACTIC CLOUDS, NEARBY GALAXIES, HIGH-REDSHIFT DISKS, AND STARBURSTS*. The Astrophysical Journal, **745(1)**, 69. [doi:10.1088/0004-637X/745/1/69](https://doi.org/10.1088/0004-637X/745/1/69)

O. Agertz et al. (2013). *TOWARD A COMPLETE ACCOUNTING OF ENERGY AND MOMENTUM FROM STELLAR FEEDBACK IN GALAXY FORMATION SIMULATIONS*. The Astrophysical Journal, **770(1)**, 25. [doi:10.1088/0004-637x/770/1/25](https://doi.org/10.1088/0004-637x/770/1/25)

V. A. Semenov et al. (2016). *NONUNIVERSAL STAR FORMATION EFFICIENCY IN TURBULENT ISM*. The Astrophysical Journal, **826(2)**, 200. [doi:10.3847/0004-637x/826/2/200](https://doi.org/10.3847/0004-637x/826/2/200)
"""
function computeEfficiencyFF(
    densities::Vector{<:Unitful.Density},
    masses::Vector{<:Unitful.Mass},
    sfrs::Vector{<:Unitful.MassFlow},
)::Vector{Float64}

    if any(isempty, [densities, masses, sfrs])

        (
            LOGGING[] &&
            @warn("computeEfficiencyFF: There is missing data, so I will return an empty array")
        )

        return Float64[]

    end

    (
        allequal(length, [densities, masses, sfrs]) ||
        throw(ArgumentError("computeEfficiencyFF: The lengths of `densities`, `masses` and `sfrs` \
        must be equal"))
    )

    ϵff = Vector{Float64}(undef, length(densities))

    for (i, (ρ, m, sfr)) in enumerate(zip(densities, masses, sfrs))

        # The efficiency will be computed only for star forming gas cells
        if iszero(m) || iszero(sfr) || ρ < THRESHOLD_DENSITY

            ϵff[i] = NaN

        else

            # Compute the free-fall time
            tff = sqrt(3π / (32 * Unitful.G * ρ))

            # Compute the depletion time
            tdep = m / sfr

            # Compute the star formation efficiency per free-fall time
            ϵff[i] = uconvert(Unitful.NoUnits, tff / tdep)

        end

    end

    return ϵff

end

"""
    computeMassRadius(
        positions::Matrix{<:Unitful.Length},
        masses::Vector{<:Unitful.Mass};
        <keyword arguments>
    )::Unitful.Length

Compute the radius containing `percent`% of the total mass.

# Arguments

  - `positions::Matrix{<:Unitful.Length}`: Positions of the cells/particles. Each column is a cell/particle and each row a dimension.
  - `masses::Vector{<:Unitful.Mass}`: Masses of the cells/particles.
  - `percent::Float64=90.0`: Target percentage of the total mass.

# Returns

  - The radius containing `percent`% of the total mass.
"""
function computeMassRadius(
    positions::Matrix{<:Unitful.Length},
    masses::Vector{<:Unitful.Mass};
    percent::Float64=90.0,
)::Unitful.Length

    (
        0 < percent <= 100 ||
        throw(ArgumentError("computeMassRadius: The argument `percent` must be between 0 and 100, \
        but I got $(percent)"))
    )

    # Check for missing data
    if any(isempty, [positions, masses])
        (
            LOGGING[] &&
            @warn("computeMassRadius: `positions` or `masses` are empty, so I will return 0s")
        )
        return zero(typeof(1.0u"kpc"))
    end

    # Compute the mass limit
    mass_limit = sum(masses) * (percent / 100.0)

    # Compute the radial distance of each cell/particle to the origin
    radial_distances = colwise(
        Euclidean(),
        positions,
        zeros(runtimeType(positions), size(positions, 1)),
    )

    sort_idxs = sortperm(radial_distances)

    # Find the mass radius
    accu_mass = 0.0u"Msun"
    target_idx = 0
    for mass in masses[sort_idxs]
        accu_mass += mass
        target_idx += 1
        accu_mass < mass_limit || break
    end

    return radial_distances[sort_idxs[target_idx]]

end

"""
    computeMassHeight(
        positions::Matrix{<:Unitful.Length},
        masses::Vector{<:Unitful.Mass};
        <keyword arguments>
    )::Unitful.Length

Compute the total height of a cylinder, of infinite radius, containing `percent`% of the total mass.

# Arguments

  - `positions::Matrix{<:Unitful.Length}`: Positions of the cells/particles. Each column is a cell/particle and each row a dimension.
  - `masses::Vector{<:Unitful.Mass}`: Masses of the cells/particles.
  - `percent::Float64=90.0`: Target percentage of the total mass.

# Returns

  - The height containing `percent`% of the total mass.
"""
function computeMassHeight(
    positions::Matrix{<:Unitful.Length},
    masses::Vector{<:Unitful.Mass};
    percent::Float64=90.0,
)::Unitful.Length

    (
        0.0 < percent <= 100.0 ||
        throw(ArgumentError("computeMassHeight: The argument `percent` must be between 0 and 100, \
        but I got $(percent)"))
    )

    # Check for missing data
    if any(isempty, [positions, masses])
        (
            LOGGING[] &&
            @warn("computeMassHeight: `positions` or `masses` are empty, so I will return 0s")
        )
        return zero(typeof(1.0u"kpc"))
    end

    # Compute the mass limit
    mass_limit = sum(masses) * (percent / 100.0)

    # Compute the vertical distance of each cell/particle to the xy plane
    heights = abs.(vec(positions[3, :]))

    sort_idxs = sortperm(heights)

    # Find the mass height
    accu_mass = 0.0u"Msun"
    target_idx = 0
    for mass in masses[sort_idxs]
        accu_mass += mass
        target_idx += 1
        accu_mass < mass_limit || break
    end

    return heights[sort_idxs[target_idx]] * 2.0

end

"""
    computeMassQty(
        quantity::Vector{<:Number},
        masses::Vector{<:Unitful.Mass};
        <keyword arguments>
    )::Number

Compute the minimum value of `quantity` that "contains" `percent`% of the total mass.

# Arguments

  - `quantity::Vector{<:Number}`: Target quantity.
  - `masses::Vector{<:Unitful.Mass}`: Masses of the cells/particles.
  - `percent::Float64=90.0`: Target percentage of the total mass.

# Returns

  - The minimum value of `quantity` that "contains" `percent`% of the total mass.
"""
function computeMassQty(
    quantity::Vector{<:Number},
    masses::Vector{<:Unitful.Mass};
    percent::Float64=90.0,
)::Number

    (
        0.0 < percent <= 100.0 ||
        throw(ArgumentError("computeMassQty: The argument `percent` must be between 0 and 100, \
        but I got $(percent)"))
    )

    # Check for missing data
    if any(isempty, [quantity, masses])
        (
            LOGGING[] &&
            @warn("computeMassQty: `quantity` or `masses` are empty, so I will return 0s")
        )
        return zero(runtimeType(quantity))
    end

    # Compute the mass limit
    mass_limit = sum(masses) * (percent / 100.0)

    sort_idxs = sortperm(quantity)

    accu_mass = 0.0u"Msun"
    target_idx = 0
    for mass in masses[sort_idxs]
        accu_mass += mass
        target_idx += 1
        accu_mass < mass_limit || break
    end

    return quantity[sort_idxs[target_idx]]

end

"""
    computeFractionWithin(
        quantity::Vector{<:Number},
        masses::Vector{<:Unitful.Mass},
        qty_limits::Tuple{<:Number,<:Number},
    )::Float64

Compute the fraction of the total mass "contained" within a given range of `quantity`.

# Arguments

  - `quantity::Vector{<:Number}`: Target quantity.
  - `masses::Vector{<:Unitful.Mass}`: Masses of the cells/particles.
  - `qty_limits::Tuple{<:Number,<:Number}`: Range of the target quantity.

# Returns

  - The fraction of the total mass "contained" within a given range of `quantity`.
"""
function computeFractionWithin(
    quantity::Vector{<:Number},
    masses::Vector{<:Unitful.Mass},
    qty_limits::Tuple{<:Number,<:Number},
)::Float64

    # Check for missing data
    if any(isempty, [quantity, masses])
        (
            LOGGING[] &&
            @warn("computeFractionWithin: `quantity` or `masses` are empty, so I will return 0")
        )
        return 0.0
    end

    # Find the indices of all the cells/particles with
    # `qty_limits[1]` <= `quantity` <= `qty_limits[2]`
    idxs = map(x -> qty_limits[1] <= x <= qty_limits[2], quantity)

    # Total mass
    M = sum(masses)

    # Mass within `qty_limits[1]` <= `quantity` <= `qty_limits[2]`
    Mq = sum(masses[idxs]; init=0.0u"Msun")

    return uconvert(Unitful.NoUnits, Mq / M)

end

"""
    icLozano2025(data_dict::Dict, component::Symbol)::Union{Function,Nothing}

Generate a function that gives the initial condition of `component` for the `i`-th cell, according to our star formation model.

!!! note

    This method implements the initial conditions of the model in Lozano et al. (2025).

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral]
          * `:gas` => ["NH  ", "NHP ", "GZ  "]
      + If `component` ∈ [:ode_cold]
          * `:gas` => ["GZ  "]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar, :Z_stellar, :gas, :hydrogen, :helium, :Z_gas, :ionized, :neutral, :br_atomic, :br_molecular, :dust_gas, :dust_stellar]
          * No blocks are required.
  - `component::Symbol`: Target component. It can only be one of the elements of [`COMPONENTS`](@ref).

# Returns

  - A function with signature `ode_ic(i::Int)::Float64`, that gives the initial condition of `component` for the `i`-th cell, according to our star formation model.

# References

E. Lozano et al. (2025). *From atoms to stars: Modelling H2 formation and its impact on galactic evolution*. Astronomy and Astrophysics, **703**, A57. [doi:10.1051/0004-6361/202554860](https://doi.org/10.1051/0004-6361/202554860)
"""
function icLozano2025(data_dict::Dict, component::Symbol)::Union{Function,Nothing}

    ################################################################################################
    # Ionized gas
    ################################################################################################

    if component == :ode_ionized

        NH  = data_dict[:gas]["NH  "]
        NHP = data_dict[:gas]["NHP "]

        ode_ic = function ionized_ic(i::Int)::Float64

            nh  = NH[i]
            nhp = NHP[i]

            return nhp / (nhp + nh)

        end

    ################################################################################################
    # Atomic gas or neutral gas (everything but the ionize, metals, and dust)
    ################################################################################################

    elseif component == :ode_atomic || component == :ode_neutral

        NH  = data_dict[:gas]["NH  "]
        NHP = data_dict[:gas]["NHP "]

        ode_ic = function atomic_ic(i::Int)::Float64

            nh  = NH[i]
            nhp = NHP[i]

            return nh / (nhp + nh)

        end

    ################################################################################################
    # Molecular gas or stars
    ################################################################################################

    elseif component ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar, :ode_dust, :ode_cold]

        ode_ic = function molecular_ic(i::Int)::Float64

            return 0.0

        end

    ################################################################################################
    # Metals
    ################################################################################################

    elseif component == :ode_metals

        GZ  = data_dict[:gas]["GZ  "]

        ode_ic = function metals_ic(i::Int)::Float64

            return setPositive(GZ[i])

        end

    elseif component ∈ [
        :Z_stellar,
        :gas,
        :hydrogen,
        :helium,
        :Z_gas,
        :ionized,
        :neutral,
        :br_atomic,
        :br_molecular,
        :dust_gas,
        :dust_stellar,
    ]

        ode_ic = nothing

    else

        throw(ArgumentError("computeFraction: `component` can only be one of the elements of \
        `COMPONENTS` (see `./src/globals/globals.jl`), but I got :$(component)"))

    end

    return ode_ic

end

"""
    icLozano2026(data_dict::Dict, component::Symbol)::Union{Function,Nothing}

Generate a function that gives the initial condition of `component` for the `i`-th cell, according to our star formation model.

!!! note

    This method implements the initial conditions of the model in Lozano et al. (2026).

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral]
          * `:gas` => ["NH  ", "NHP ", "GZ  "]
      + If `component` ∈ [:ode_cold]
          * `:gas` => ["GZ  "]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar, :Z_stellar, :gas, :hydrogen, :helium, :Z_gas, :ionized, :neutral, :br_atomic, :br_molecular, :dust_gas, :dust_stellar]
          * No blocks are required.
  - `component::Symbol`: Target component. It can only be one of the elements of [`COMPONENTS`](@ref).

# Returns

  - A function with signature `ode_ic(i::Int)::Float64`, that gives the initial condition of `component` for the `i`-th cell, according to our star formation model.
"""
function icLozano2026(data_dict::Dict, component::Symbol)::Union{Function,Nothing}

    ################################################################################################
    # Ionized gas
    ################################################################################################

    if component == :ode_ionized

        NH  = data_dict[:gas]["NH  "]
        NHP = data_dict[:gas]["NHP "]
        GZ  = data_dict[:gas]["GZ  "]

        ode_ic = function ionized_ic(i::Int)::Float64

            nh  = NH[i]
            nhp = NHP[i]
            Z   = GZ[i]

            return (1.0 - setPositive(Z)) * nhp / (nhp + nh)

        end

    ################################################################################################
    # Atomic gas or neutral gas (everything but the ionize, metals, and dust)
    ################################################################################################

    elseif component == :ode_atomic || component == :ode_neutral

        NH  = data_dict[:gas]["NH  "]
        NHP = data_dict[:gas]["NHP "]
        GZ  = data_dict[:gas]["GZ  "]

        ode_ic = function atomic_ic(i::Int)::Float64

            nh  = NH[i]
            nhp = NHP[i]
            Z   = GZ[i]

            return (1.0 - setPositive(Z)) * nh / (nhp + nh)

        end

    ################################################################################################
    # Molecular gas or stars
    ################################################################################################

    elseif component ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]

        ode_ic = function molecular_ic(i::Int)::Float64

            return 0.0

        end

    ################################################################################################
    # Metals
    ################################################################################################

    elseif component == :ode_metals

        NH  = data_dict[:gas]["NH  "]
        NHP = data_dict[:gas]["NHP "]
        GZ  = data_dict[:gas]["GZ  "]

        ode_ic = function metals_ic(i::Int)::Float64

            nh  = NH[i]
            nhp = NHP[i]
            Z   = GZ[i]

            metallicity = setPositive(Z)
            fn = (1 - metallicity) * nh / (nhp + nh)

            return metallicity * (1.0 - AREPO_SFM.Cxd * fn)

        end

    ################################################################################################
    # Dust
    ################################################################################################

    elseif component == :ode_dust

        NH  = data_dict[:gas]["NH  "]
        NHP = data_dict[:gas]["NHP "]
        GZ  = data_dict[:gas]["GZ  "]

        ode_ic = function dust_ic(i::Int)::Float64

            nh  = NH[i]
            nhp = NHP[i]
            Z   = GZ[i]

            metallicity = setPositive(Z)
            fn = (1.0 - metallicity) * nh / (nhp + nh)

            return metallicity * AREPO_SFM.Cxd * fn

        end

    ################################################################################################
    # Cold gas (everything but atomic and ionized gas)
    ################################################################################################

    elseif component == :ode_cold

        GZ = data_dict[:gas]["GZ  "]

        ode_ic = function cold_ic(i::Int)::Float64

            return setPositive(GZ[i])

        end

    elseif component ∈ [
        :Z_stellar,
        :gas,
        :hydrogen,
        :helium,
        :Z_gas,
        :ionized,
        :neutral,
        :br_atomic,
        :br_molecular,
        :dust_gas,
        :dust_stellar,
    ]

        ode_ic = nothing

    else

        throw(ArgumentError("computeFraction: `component` can only be one of the elements of \
        `COMPONENTS` (see `./src/globals/globals.jl`), but I got :$(component)"))

    end

    return ode_ic

end

"""
    icLozano2027(data_dict::Dict, component::Symbol)::Union{Function,Nothing}

Generate a function that gives the initial condition of `component` for the `i`-th cell, according to our star formation model.

!!! note

    This method implements the initial conditions of the model in Lozano et al. (2027).

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral]
          * `:gas` => ["NH  ", "NHP ", "GZ  ", "GDZ "]
      + If `component` ∈ [:ode_cold]
          * `:gas` => ["GZ  ", "GDZ "]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar, :Z_stellar, :gas, :hydrogen, :helium, :Z_gas, :ionized, :neutral, :br_atomic, :br_molecular, :dust_gas, :dust_stellar]
          * No blocks are required.
  - `component::Symbol`: Target component. It can only be one of the elements of [`COMPONENTS`](@ref).

# Returns

  - A function with signature `ode_ic(i::Int)::Float64`, that gives the initial condition of `component` for the `i`-th cell, according to our star formation model.
"""
function icLozano2027(data_dict::Dict, component::Symbol)::Union{Function,Nothing}

    ################################################################################################
    # Ionized gas
    ################################################################################################

    if component == :ode_ionized

        NH  = data_dict[:gas]["NH  "]
        NHP = data_dict[:gas]["NHP "]
        GDZ = data_dict[:gas]["GDZ "]
        GZ  = data_dict[:gas]["GZ  "]

        ode_ic = function ionized_ic(i::Int)::Float64

            nh  = NH[i]
            nhp = NHP[i]
            DZ  = GDZ[i]
            Z   = GZ[i]

            # Compute the gas fraction for the `i`-cell
            fg = 1.0 - setPositive(Z) - setPositive(DZ)

            return fg * nhp / (nhp + nh)

        end

    ################################################################################################
    # Atomic gas or neutral gas (everything but the ionize, metals, and dust)
    ################################################################################################

    elseif component == :ode_atomic || component == :ode_neutral

        NH  = data_dict[:gas]["NH  "]
        NHP = data_dict[:gas]["NHP "]
        GDZ = data_dict[:gas]["GDZ "]
        GZ  = data_dict[:gas]["GZ  "]

        ode_ic = function atomic_ic(i::Int)::Float64

            nh  = NH[i]
            nhp = NHP[i]
            DZ  = GDZ[i]
            Z   = GZ[i]

            # Compute the gas fraction for the `i`-cell
            fg = 1.0 - setPositive(Z) - setPositive(DZ)

            return fg * nh / (nhp + nh)

        end

    ################################################################################################
    # Molecular gas or stars
    ################################################################################################

    elseif component ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]

        ode_ic = function molecular_ic(i::Int)::Float64

            return 0.0

        end

    ################################################################################################
    # Metals
    ################################################################################################

    elseif component == :ode_metals

        GZ = data_dict[:gas]["GZ  "]

        ode_ic = function metals_ic(i::Int)::Float64

            return setPositive(GZ[i])

        end

    ################################################################################################
    # Dust
    ################################################################################################

    elseif component == :ode_dust

        GDZ = data_dict[:gas]["GDZ "]

        ode_ic = function dust_ic(i::Int)::Float64

            return setPositive(GDZ[i])

        end

    ################################################################################################
    # Cold gas (everything but atomic and ionized gas)
    ################################################################################################

    elseif component == :ode_cold

        GDZ = data_dict[:gas]["GDZ "]
        GZ  = data_dict[:gas]["GZ  "]

        ode_ic = function cold_ic(i::Int)::Float64

            DZ = GDZ[i]
            Z  = GZ[i]

            return setPositive(Z) + setPositive(DZ)

        end

    elseif component ∈ [
        :Z_stellar,
        :gas,
        :hydrogen,
        :helium,
        :Z_gas,
        :ionized,
        :neutral,
        :br_atomic,
        :br_molecular,
        :dust_gas,
        :dust_stellar,
    ]

        ode_ic = nothing

    else

        throw(ArgumentError("computeFraction: `component` can only be one of the elements of \
        `COMPONENTS` (see `./src/globals/globals.jl`), but I got :$(component)"))

    end

    return ode_ic

end

"""
    initialConditionFunction(data_dict::Dict, component::Symbol)::Union{Function,Nothing}

Generate a function that gives the initial condition of `component` for the `i`-th cell, according to our star formation model.

!!! note

    This method implements the initial conditions of the default model.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral]
          * `:gas` => ["NH  ", "NHP ", "GZ  "]
      + If `component` ∈ [:ode_cold]
          * `:gas` => ["GZ  "]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar, :Z_stellar, :gas, :hydrogen, :helium, :Z_gas, :ionized, :neutral, :br_atomic, :br_molecular, :dust_gas, :dust_stellar]
          * No blocks are required.
  - `component::Symbol`: Target component. It can only be one of the elements of [`COMPONENTS`](@ref).

# Returns

  - A function with signature `ode_ic(i::Int)::Float64`, that gives the initial condition of `component` for the `i`-th cell, according to our star formation model.
"""
function initialConditionFunction(data_dict::Dict, component::Symbol)::Union{Function,Nothing}

    ################################################################################################
    # Ionized gas
    ################################################################################################

    if component == :ode_ionized

        NH  = data_dict[:gas]["NH  "]
        NHP = data_dict[:gas]["NHP "]
        GZ  = data_dict[:gas]["GZ  "]

        ode_ic = function ionized_ic(i::Int)::Float64

            nh  = NH[i]
            nhp = NHP[i]
            Z   = GZ[i]

            return (1.0 - setPositive(Z)) * nhp / (nhp + nh)

        end

    ################################################################################################
    # Atomic gas or neutral gas (everything but the ionize, metals, and dust)
    ################################################################################################

    elseif component == :ode_atomic || component == :ode_neutral

        NH  = data_dict[:gas]["NH  "]
        NHP = data_dict[:gas]["NHP "]
        GZ  = data_dict[:gas]["GZ  "]

        ode_ic = function atomic_ic(i::Int)::Float64

            nh  = NH[i]
            nhp = NHP[i]
            Z   = GZ[i]

            return (1.0 - setPositive(Z)) * nh / (nhp + nh)

        end

    ################################################################################################
    # Molecular gas or stars
    ################################################################################################

    elseif component ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]

        ode_ic = function molecular_ic(i::Int)::Float64

            return 0.0

        end

    ################################################################################################
    # Metals
    ################################################################################################

    elseif component == :ode_metals

        # NH  = data_dict[:gas]["NH  "]
        # NHP = data_dict[:gas]["NHP "]
        GZ  = data_dict[:gas]["GZ  "]

        ode_ic = function metals_ic(i::Int)::Float64

            # nh  = NH[i]
            # nhp = NHP[i]
            # Z   = GZ[i]

            # metallicity = setPositive(Z)
            # fn = (1 - metallicity) * nh / (nhp + nh)

            # return metallicity * (1.0 - AREPO_SFM.Cxd * fn)

            return setPositive(GZ[i])

        end

    ################################################################################################
    # Dust
    ################################################################################################

    elseif component == :ode_dust

        # NH  = data_dict[:gas]["NH  "]
        # NHP = data_dict[:gas]["NHP "]
        GZ  = data_dict[:gas]["GZ  "]

        ode_ic = function dust_ic(i::Int)::Float64

            # nh  = NH[i]
            # nhp = NHP[i]
            # Z   = GZ[i]

            # metallicity = setPositive(Z)
            # fn = (1.0 - metallicity) * nh / (nhp + nh)

            # return metallicity * AREPO_SFM.Cxd * fn

            return 0.0

        end

    ################################################################################################
    # Cold gas (everything but atomic and ionized gas)
    ################################################################################################

    elseif component == :ode_cold

        GZ = data_dict[:gas]["GZ  "]

        ode_ic = function cold_ic(i::Int)::Float64

            return setPositive(GZ[i])

        end

    elseif component ∈ [
        :Z_stellar,
        :gas,
        :hydrogen,
        :helium,
        :Z_gas,
        :ionized,
        :neutral,
        :br_atomic,
        :br_molecular,
        :dust_gas,
        :dust_stellar,
    ]

        ode_ic = nothing

    else

        throw(ArgumentError("computeFraction: `component` can only be one of the elements of \
        `COMPONENTS` (see `./src/globals/globals.jl`), but I got :$(component)"))

    end

    return ode_ic

end

"""
    dustInitialConditionFunction(data_dict::Dict)::Function

Generate a function that gives the dust fraction that the `i`-th cell would have if it entered the
star formation routine.

  - If the cell never entered the routine (the stored fZ + fd is NaN or not positive), the initial
    condition of Hirashita (2012) (eq. 18), for silicate and graphite, capped at Z:

        fd = min(Cxsi * X_Si + Cxc * X_C, Z)

  - If the cell entered the routine before, the dust-to-metal ratio of its last integration,
    applied to the current metallicity, capped at the maximum dust fraction:

        fd = min(fd_prev / (fZ_prev + fd_prev) * Z, fd_max), with fd_max = min(Cmxsi * X_Si + Cmxc * X_C, Z)

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present:

      + `:gas` => ["GZ  ", "GMET", "FRAC"]

    If "FRAC" is empty, every cell is treated as if it never entered the routine.

# Returns

  - A function with signature `dust_ic(i::Int)::Float64`, that gives the dust fraction of the
    `i`-th cell.
"""
function dustInitialConditionFunction(data_dict::Dict)::Function

    GZ   = data_dict[:gas]["GZ  "]
    GMET = data_dict[:gas]["GMET"]
    FRAC = data_dict[:gas]["FRAC"]

    # Rows of Si and C in "GMET"
    i_Si = ELEMENT_INDEX[:Si]
    i_C  = ELEMENT_INDEX[:C]

    # Rows of the metal and dust fractions in "FRAC"
    i_fZ = SFM_IDX[:ode_metals]
    i_fd = SFM_IDX[:ode_dust]

    dust_ic = function dust_fraction(i::Int)::Float64

        Z, X_Si, X_C = cleanAbundances(GZ[i], GMET[i_Si, i], GMET[i_C, i])

        fZ_prev = FRAC[i_fZ, i]
        fd_prev = FRAC[i_fd, i]

        # The cell entered the routine before
        if fZ_prev + fd_prev > 0.0

            # Maximum dust fraction (capped at Z)
            fd_max = min(AREPO_SFM.Cmxsi * X_Si + AREPO_SFM.Cmxc * X_C, Z)

            # Dust-to-metal ratio of the last integration
            return min(fd_prev / (fZ_prev + fd_prev) * Z, fd_max)

        end

        # First entry: Hirashita (2012), eq. 18, silicate + graphite, capped at Z
        return min(AREPO_SFM.Cxsi * X_Si + AREPO_SFM.Cxc * X_C, Z)

    end

    return dust_ic

end

"""
    icPaper2(data_dict::Dict, component::Symbol)::Union{Function,Nothing}

Generate a function that gives the value of `component` for the `i`-th cell, for cells without valid results of our star formation model (cells that never entered the routine, or that are no longer star forming, so their stored fractions are stale).

The value is what the model would assign to the cell if it entered the routine:

  - The gas phases and the stars are reset from the current state of the cell (as on every entry), with the ionized and neutral fractions of hydrogen from AREPO. The helium mass is distributed among the gas phases, as in the model.
  - The dust is carried as the dust-to-metal ratio of the last integration (see [`dustInitialConditionFunction`](@ref)), which is the only quantity of the model that persists between entries.

!!! note

    This method implements the initial conditions of the model in our Paper 2.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_neutral]
          * `:gas` => ["NH  ", "NHP ", "GZ  "]
      + If `component` ∈ [:ode_metals, :ode_dust]
          * `:gas` => ["GZ  ", "GMET", "FRAC"]
      + If `component` ∈ [:ode_cold]
          * `:gas` => ["GZ  "]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar, :Z_stellar, :gas, :hydrogen, :helium, :Z_gas, :ionized, :neutral, :br_atomic, :br_molecular, :dust_gas, :dust_stellar]
          * No blocks are required.
  - `component::Symbol`: Target component. It can only be one of the elements of [`COMPONENTS`](@ref).

# Returns

  - A function with signature `ode_ic(i::Int)::Float64`, that gives the value of `component` for the `i`-th cell, according to our star formation model.
"""
function icPaper2(data_dict::Dict, component::Symbol)::Union{Function,Nothing}

    ################################################################################################
    # Ionized gas
    ################################################################################################

    if component == :ode_ionized

        NH  = data_dict[:gas]["NH  "]
        NHP = data_dict[:gas]["NHP "]
        GZ  = data_dict[:gas]["GZ  "]

        ode_ic = function ionized_ic(i::Int)::Float64

            nh  = NH[i]
            nhp = NHP[i]
            Z   = cleanMetallicity(GZ[i])

            return (1.0 - Z) * nhp / (nhp + nh)

        end

    ################################################################################################
    # Atomic gas or neutral gas (everything but the ionized gas, stars, metals, and dust)
    ################################################################################################

    elseif component == :ode_atomic || component == :ode_neutral

        NH  = data_dict[:gas]["NH  "]
        NHP = data_dict[:gas]["NHP "]
        GZ  = data_dict[:gas]["GZ  "]

        ode_ic = function atomic_ic(i::Int)::Float64

            nh  = NH[i]
            nhp = NHP[i]
            Z   = cleanMetallicity(GZ[i])

            # All the neutral gas starts as atomic
            return (1.0 - Z) * nh / (nhp + nh)

        end

    ################################################################################################
    # Molecular gas or stars
    ################################################################################################

    elseif component ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]

        ode_ic = function molecular_ic(i::Int)::Float64

            return 0.0

        end

    ################################################################################################
    # Metals (gas phase)
    ################################################################################################

    elseif component == :ode_metals

        GZ = data_dict[:gas]["GZ  "]

        dust_ic = dustInitialConditionFunction(data_dict)

        ode_ic = function metals_ic(i::Int)::Float64

            # The metals that are not in dust (fd <= Z, so fZ >= 0)
            return cleanMetallicity(GZ[i]) - dust_ic(i)

        end

    ################################################################################################
    # Dust
    ################################################################################################

    elseif component == :ode_dust

        ode_ic = dustInitialConditionFunction(data_dict)

    ################################################################################################
    # Cold gas (everything but atomic and ionized gas)
    ################################################################################################

    elseif component == :ode_cold

        GZ = data_dict[:gas]["GZ  "]

        ode_ic = function cold_ic(i::Int)::Float64

            # fm + fs + fZ + fd = 0 + 0 + (Z - fd) + fd = Z
            return cleanMetallicity(GZ[i])

        end

    elseif component ∈ [
        :Z_stellar,
        :gas,
        :hydrogen,
        :helium,
        :Z_gas,
        :ionized,
        :neutral,
        :br_atomic,
        :br_molecular,
        :dust_gas,
        :dust_stellar,
    ]

        ode_ic = nothing

    else

        throw(ArgumentError("icPaper2: `component` can only be one of the elements of \
        `COMPONENTS` (see `./src/globals/globals.jl`), but I got :$(component)"))

    end

    return ode_ic

end

"""
    computeFraction(
        data_dict::Dict,
        component::Symbol;
        <keyword arguments>
    )::Vector{Float64}

Compute the fraction of a given `component` in each cell/particle.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` == :Z_stellar
          * `:stellar` => ["GZ2 "]
      + If `component` == :dust_stellar
          * `:stellar` => ["GDZ2"]
      + If `component` ∈ [:gas, :hydrogen, :helium]:
          * `:gas` => ["MASS"]
      + If `component` == :Z_gas
          * `:gas` => ["MASS", "GZ  "]
      + If `component` == :dust_gas
          * `:gas` => ["MASS", "GDZ "]
      + If `component` ∈ [:ionized, :neutral]
          * `:gas` => ["MASS", "NH  ", "NHP "]
      + If `component` ∈ [:br_atomic, :br_molecular]
          * `:gas` => ["MASS", "NH  ", "NHP ", "PRES"]
      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral, :ode_cold]
          * `:gas` => ["MASS", "NH  ", "NHP ", "FRAC", "RHO ", "GZ  ", "GDZ , "GMET"]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]
          * `:gas` => ["MASS", "FRAC", "RHO "]
  - `component::Symbol`: Target component. It can only be one of the elements of [`COMPONENTS`](@ref) (except :stellar, :dark_matter, and :black_hole).
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The fraction of `component` in each cell/particle.

# References

L. Blitz et al. (2006). *The Role of Pressure in GMC Formation II: The H2-Pressure Relation*. The Astrophysical Journal, **650(2)**, 933. [doi:10.1086/505417](https://doi.org/10.1086/505417)
"""
function computeFraction(
    data_dict::Dict,
    component::Symbol;
    ic_gen::Function=initialConditionFunction,
)::Vector{Float64}

    # Initial condition for our star formation model
    ode_ic = ic_gen(data_dict, component)

    if isnothing(ode_ic)

        return _compute_fraction(data_dict, component)

    end

    return _compute_fraction(data_dict, component, ode_ic)

end

"""
    _compute_fraction(data_dict::Dict, component::Symbol)::Vector{Float64}

Compute the fraction of a given non :ode `component` in each cell/particle.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` == :Z_stellar
          * `:stellar` => ["GZ2 "]
      + If `component` == :dust_stellar
          * `:stellar` => ["GDZ2"]
      + If `component` ∈ [:gas, :hydrogen, :helium]:
          * `:gas` => ["MASS"]
      + If `component` == :Z_gas
          * `:gas` => ["MASS", "GZ  "]
      + If `component` == :dust_gas
          * `:gas` => ["MASS", "GDZ "]
      + If `component` ∈ [:ionized, :neutral]
          * `:gas` => ["MASS", "NH  ", "NHP "]
      + If `component` ∈ [:br_atomic, :br_molecular]
          * `:gas` => ["MASS", "NH  ", "NHP ", "PRES"]
  - `component::Symbol`: Target component. It can only be one of the non :ode elements of [`COMPONENTS`](@ref) (except :stellar, :dark_matter, and :black_hole).

# Returns

  - The fraction of `component` in each cell/particle.

# References

L. Blitz et al. (2006). *The Role of Pressure in GMC Formation II: The H2-Pressure Relation*. The Astrophysical Journal, **650(2)**, 933. [doi:10.1086/505417](https://doi.org/10.1086/505417)
"""
function _compute_fraction(data_dict::Dict, component::Symbol)::Vector{Float64}

    ######################
    # Stellar metallicity
    ######################

    if component == :Z_stellar

        Z = data_dict[:stellar]["GZ2 "]

        if isempty(Z)

            LOGGING[] && @warn("_compute_fraction: I could not compute the stellar metallicity")

            fractions = Float64[]

        else

            fractions = setPositive(Z)

        end

        return fractions

    elseif component == :dust_stellar

        Zd = data_dict[:stellar]["GDZ2"]

        if isempty(Zd)

            (
                LOGGING[] &&
                @warn("_compute_fraction: I could not compute the stellar dust metallicity")
            )

            fractions = Float64[]

        else

            fractions = setPositive(Zd)

        end

        return fractions

    end

    dg   = data_dict[:gas]
    mass = dg["MASS"]

    # If there is no gas, return an empty array
    if isempty(mass)

        LOGGING[] && @warn("_compute_fraction: There is no data for the gas cells!")

        return Float64[]

    end

    # Compute the number of gas cells
    n_cells = length(mass)

    ############
    # Total gas
    ############

    if component == :gas

        fractions = ones(n_cells)

    ###########
    # Hydrogen
    ###########

    elseif component == :hydrogen

        fractions = fill(HYDROGEN_MASSFRAC[], n_cells)

    #########
    # Helium
    #########

    elseif component == :helium

        fractions = fill(1.0 - HYDROGEN_MASSFRAC[], n_cells)

    ##################
    # Gas metallicity
    ##################

    elseif component == :Z_gas

        Z = dg["GZ  "]

        if isempty(Z)

            (
                LOGGING[] &&
                @warn("_compute_fraction: I could not compute the gas metallicity. \
                The block 'GZ  ' is empty")
            )

            fractions = Float64[]

        else

            fractions = setPositive(Z)

        end

    #######################
    # Gas dust metallicity
    #######################

    elseif component == :dust_gas

        Zd = dg["GDZ "]

        if isempty(Zd)

            (
                LOGGING[] &&
                @warn("_compute_fraction: I could not compute the gas dust metallicity. \
                The block 'GDZ ' is empty")
            )

            fractions = Float64[]

        else

            fractions = setPositive(Zd)

        end

    #####################################
    # Ionized gas (using the Arepo data)
    #####################################

    elseif component == :ionized

        nh  = dg["NH  "]
        nhp = dg["NHP "]

        if isempty(nhp)

            (
                LOGGING[] &&
                @warn("_compute_fraction: I could not compute the neutral fraction. \
                The block 'NHP ' is empty")
            )

            fractions = Float64[]

        elseif isempty(nh)

            fractions = nhp

        else

            fractions = @. nhp / (nhp + nh)

        end

    #####################################
    # Neutral gas (using the Arepo data)
    #####################################

    elseif component == :neutral

        nh  = dg["NH  "]
        nhp = dg["NHP "]

        if isempty(nh)

            (
                LOGGING[] &&
                @warn("_compute_fraction: I could not compute the neutral fraction. \
                The block 'NH  ' is empty")
            )

            fractions = Float64[]

        elseif isempty(nhp)

            fractions = nh

        else

            fractions = @. nh / (nhp + nh)

        end

    ######################################################
    # Atomic gas (using the Blitz et al. (2006) relation)
    ######################################################

    elseif component == :br_atomic

        nh  = dg["NH  "]
        nhp = dg["NHP "]
        P   = dg["PRES"]

        if any(isempty, [nh, P])

            (
                LOGGING[] &&
                @warn("_compute_fraction: I could not compute the BR atomic fraction. \
                The blocks 'NH  ' and/or 'P   ' are empty")
            )

            fractions = Float64[]

        else

            relative_pressure = @. uconvert(Unitful.NoUnits, P / P0)^ALPHA_BLITZ

            # Compute the fraction of neutral gas that is atomic hydrogen according
            # to the pressure relation in Blitz et al. (2006)
            fa = @. relative_pressure / (1.0 + relative_pressure)

            # Compute the fraction of neutral gas according to Arepo
            if isempty(nhp)
                fn = nh
            else
                fn = @. nh / (nhp + nh)
            end

            fractions = fa .* fn

        end

    #########################################################
    # Molecular gas (using the Blitz et al. (2006) relation)
    #########################################################

    elseif component == :br_molecular

        nh  = dg["NH  "]
        nhp = dg["NHP "]
        P   = dg["PRES"]

        if any(isempty, [nh, P])

            (
                LOGGING[] &&
                @warn("_compute_fraction: I could not compute the BR molecular fraction. \
                The blocks 'NH  ' and/or 'P   ' are empty")
            )

            fractions = Float64[]

        else

            relative_pressure = @. uconvert(Unitful.NoUnits, P / P0)^ALPHA_BLITZ

            # Compute the fraction of neutral gas that is molecular hydrogen according
            # to the pressure relation in Blitz et al. (2006)
            fm = @. 1.0 / (1.0 + relative_pressure)

            # Compute the fraction of neutral gas according to Arepo
            if isempty(nhp)
                fn = nh
            else
                fn = @. nh / (nhp + nh)
            end

            fractions = fm .* fn

        end

    else

        throw(ArgumentError("_compute_fraction: `component` can only be one of the non :ode \
        elements of `COMPONENTS` (except :stellar, :dark_matter, and :black_hole, see \
        `./src/globals/globals.jl`), but I got :$(component)"))

    end

    return fractions

end


"""
    _compute_fraction(
        data_dict::Dict,
        component::Symbol,
        ode_ic::F,
    )::Vector{Float64} where {F<:Function}

Compute the fraction of a given :ode `component` in each cell/particle.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral, :ode_cold]
          * `:gas` => ["MASS", "NH  ", "NHP ", "FRAC", "RHO ", "GZ  ", "GDZ ", "GMET"]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]
          * `:gas` => ["MASS", "FRAC", "RHO "]
  - `component::Symbol`: Target component. It can only be one of the :ode elements of [`COMPONENTS`](@ref).
  - `ode_ic::F`: Function that gives the initial value of `component` for the `i`-th cell/particle. It must have the signature `ode_ic(i::Int)::Float64`.

# Returns

  - The fraction of `component` in each cell/particle.
"""
function _compute_fraction(
    data_dict::Dict,
    component::Symbol,
    ode_ic::F,
)::Vector{Float64} where {F<:Function}

    dg   = data_dict[:gas]
    mass = dg["MASS"]

    # If there is no gas, return an empty array
    if isempty(mass)

        LOGGING[] && @warn("_compute_fraction: There is no data for the gas cells!")

        return Float64[]

    end

    # Compute the number of gas cells
    n_cells = length(mass)

    frac = dg["FRAC"]
    ρc   = dg["RHO "]

    if any(isempty, [frac, ρc])

        (
            LOGGING[] &&
            @warn("_compute_fraction: I could not compute the $(component) fraction. \
            The blocks 'FRAC' and/or 'RHO ' are empty")
        )

        return Float64[]

    else

        ##################################################################
        # Ionized, atomic, molecular, stellar, metals, and dust fractions
        ##################################################################

        if component ∈ [
            :ode_ionized,
            :ode_atomic,
            :ode_molecular,
            :ode_stellar,
            :ode_metals,
            :ode_dust,
        ]

            fg = view(frac, SFM_IDX[component], :)

            fractions = Vector{Float64}(undef, n_cells)

            Threads.@threads for i in eachindex(fractions)

                if !isnan(fg[i]) && ρc[i] >= THRESHOLD_DENSITY

                    # Fraction according to our SF model
                    fractions[i] = fg[i]

                else

                    # When there is no data from the model or the density is below the SF threshold,
                    # use the initial condition of the model
                    fractions[i] = ode_ic(i)

                end

            end

        #############################
        # Molecular-stellar fraction
        #############################

        elseif component == :ode_molecular_stellar

            fm = view(frac, SFM_IDX[:ode_molecular], :)
            fs = view(frac, SFM_IDX[:ode_stellar], :)

            fractions = Vector{Float64}(undef, n_cells)

            Threads.@threads for i in eachindex(fractions)

                if !isnan(fm[i]) && ρc[i] >= THRESHOLD_DENSITY

                    # Fraction of molecular hydrogen according to our SF model
                    fractions[i] = fm[i] + fs[i]

                else

                    # When there is no data from the model or the density is below the SF threshold,
                    # use the initial condition of the model
                    fractions[i] = ode_ic(i)

                end

            end

        #################################################################
        # Neutral fraction (everything but the ionize, metals, and dust)
        #################################################################

        elseif component == :ode_neutral

            fa = view(frac, SFM_IDX[:ode_atomic], :)
            fm = view(frac, SFM_IDX[:ode_molecular], :)
            fs = view(frac, SFM_IDX[:ode_stellar], :)

            fractions = Vector{Float64}(undef, n_cells)

            Threads.@threads for i in eachindex(fractions)

                if !isnan(fa[i]) && ρc[i] >= THRESHOLD_DENSITY

                    # Fraction of neutral hydrogen according to our SF model
                    fractions[i] = fa[i] + fm[i] + fs[i]

                else

                    # When there is no data from the model or the density is below the SF threshold,
                    # use the initial condition of the model
                    fractions[i] = ode_ic(i)

                end

            end

        ############################################################
        # Cold fraction (everything but the atomic and ionized gas)
        ############################################################

        elseif component == :ode_cold

            fi = view(frac, SFM_IDX[:ode_ionized], :)
            fa = view(frac, SFM_IDX[:ode_atomic], :)

            fractions = Vector{Float64}(undef, n_cells)

            Threads.@threads for i in eachindex(fractions)

                if !isnan(fa[i]) && ρc[i] >= THRESHOLD_DENSITY

                    # Fraction of cold hydrogen according to our SF model
                    fractions[i] = 1.0 - fa[i] - fi[i]

                else

                    # When there is no data from the model or the density is below the SF threshold,
                    # use the initial condition of the model
                    fractions[i] = ode_ic(i)

                end

            end


        else

            throw(ArgumentError("_compute_fraction: `component` can only be one of the :ode \
            elements of `COMPONENTS` (see `./src/globals/globals.jl`), but I got :$(component)"))

        end

    end

    return fractions

end

"""
    computeFractionChange(
        data_dict::Dict,
        component::Symbol,
        ode_ic::F,
    )::Tuple{Vector{Float64},Vector{<:Unitful.Mass}} where {F<:Function}

Compute the relative change in the fraction of a given :ode `component` in each cell/particle.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral, :ode_cold]
          * `:gas` => ["MASS", "NH  ", "NHP ", "FRAC", "RHO ", "GZ  ", "GDZ ", "GMET"]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]
          * `:gas` => ["MASS", "FRAC", "RHO "]
  - `component::Symbol`: Target component. It can only be one of the :ode elements of [`COMPONENTS`](@ref).
  - `ode_ic::F`: Function that gives the initial value of `component` for the `i`-th cell/particle. It must have the signature `ode_ic(i::Int)::Float64`.

# Returns

  - A Tuple with two vectors:
    -The relative change in fraction of `component` in each cell/particle.
    -The change in mass of `component` in each cell/particle.
"""
function computeFractionChange(
    data_dict::Dict,
    component::Symbol,
    ode_ic::F,
)::Tuple{Vector{Float64},Vector{<:Unitful.Mass}} where {F<:Function}

    dg   = data_dict[:gas]
    mass = dg["MASS"]

    # If there is no gas, return an empty array
    if isempty(mass)

        LOGGING[] && @warn("computeFractionChange: There is no data for the gas cells!")

        return Float64[], Unitful.Mass[]

    end

    # Compute the number of gas cells
    n_cells = length(mass)

    frac = dg["FRAC"]
    ρc   = dg["RHO "]

    if any(isempty, [frac, ρc])

        (
            LOGGING[] &&
            @warn("computeFractionChange: I could not compute the $(component) fraction change. \
            The blocks 'FRAC' and/or 'RHO ' are empty")
        )

        return Float64[], Unitful.Mass[]

    else

        ##################################################################
        # Ionized, atomic, molecular, stellar, metals, and dust fractions
        ##################################################################

        if component ∈ [
            :ode_ionized,
            :ode_atomic,
            :ode_molecular,
            :ode_stellar,
            :ode_metals,
            :ode_dust,
        ]

            fg = view(frac, SFM_IDX[component], :)

            change = fill(NaN, n_cells)
            Δm     = fill(NaN*u"Msun", n_cells)

            Threads.@threads for i in eachindex(change)

                ic = ode_ic(i)
                iszero(ic) && continue

                if !isnan(fg[i]) && ρc[i] >= THRESHOLD_DENSITY

                    change[i] = (fg[i] - ic) / ic
                    Δm[i]     = (fg[i] - ic) * mass[i]

                end

            end

        #############################
        # Molecular-stellar fraction
        #############################

        elseif component == :ode_molecular_stellar

            fm = view(frac, SFM_IDX[:ode_molecular], :)
            fs = view(frac, SFM_IDX[:ode_stellar], :)

            change = fill(NaN, n_cells)
            Δm     = fill(NaN*u"Msun", n_cells)

            Threads.@threads for i in eachindex(change)

                ic = ode_ic(i)
                iszero(ic) && continue

                if !isnan(fm[i]) && ρc[i] >= THRESHOLD_DENSITY

                    change[i] = (fm[i] + fs[i] - ic) / ic
                    Δm[i]     = (fm[i] + fs[i] - ic) * mass[i]

                end

            end

        #################################################################
        # Neutral fraction (everything but the ionize, metals, and dust)
        #################################################################

        elseif component == :ode_neutral

            fa = view(frac, SFM_IDX[:ode_atomic], :)
            fm = view(frac, SFM_IDX[:ode_molecular], :)
            fs = view(frac, SFM_IDX[:ode_stellar], :)

            change = fill(NaN, n_cells)
            Δm     = fill(NaN*u"Msun", n_cells)

            Threads.@threads for i in eachindex(change)

                ic = ode_ic(i)
                iszero(ic) && continue

                if !isnan(fa[i]) && ρc[i] >= THRESHOLD_DENSITY

                    change[i] = (fa[i] + fm[i] + fs[i] - ic) / ic
                    Δm[i]     = (fa[i] + fm[i] + fs[i] - ic) * mass[i]

                end

            end

        ############################################################
        # Cold fraction (everything but the atomic and ionized gas)
        ############################################################

        elseif component == :ode_cold

            fi = view(frac, SFM_IDX[:ode_ionized], :)
            fa = view(frac, SFM_IDX[:ode_atomic], :)

            change = fill(NaN, n_cells)
            Δm     = fill(NaN*u"Msun", n_cells)

            Threads.@threads for i in eachindex(change)

                ic = ode_ic(i)
                iszero(ic) && continue

                if !isnan(fa[i]) && ρc[i] >= THRESHOLD_DENSITY

                    change[i] = ((1.0 - fa[i] - fi[i]) - ic) / ic
                    Δm[i]     = ((1.0 - fa[i] - fi[i]) - ic) * mass[i]

                end

            end


        else

            throw(ArgumentError("computeFractionChange: `component` can only be one of the :ode \
            elements of `COMPONENTS` (see `./src/globals/globals.jl`), but I got :$(component)"))

        end

    end

    return change, Δm

end

###################
# Derive functions
###################

@doc raw"""
    computeClumpingFactor(
        data_dict::Dict,
        component::Symbol;
        <keyword arguments>
    )::Float64

Compute the clumping factor,

```math
C_\rho = \frac{\langle \rho^2 \rangle}{\langle \rho \rangle^2} \, .
```

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:gas, :hydrogen, :helium]:
          * `:gas` => ["MASS", "RHO "]
      + If `component` == :Z_gas
          * `:gas` => ["MASS", "GZ  ", "RHO "]
      + If `component` == :dust_gas
          * `:gas` => ["MASS", "GDZ ", "RHO "]
      + If `component` ∈ [:ionized, :neutral]
          * `:gas` => ["MASS", "NH  ", "NHP ", "RHO "]
      + If `component` ∈ [:br_atomic, :br_molecular]
          * `:gas` => ["MASS", "NH  ", "NHP ", "PRES", "RHO "]
      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral, :ode_cold]
          * `:gas` => ["MASS", "NH  ", "NHP ", "FRAC", "RHO ", "GZ  ", "GDZ ", "GMET"]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]
          * `:gas` => ["MASS", "FRAC", "RHO "]
  - `component::Symbol`: Target component. It can only be one of the gas elements of [`COMPONENTS`](@ref).
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The clumping factor.
"""
function computeClumpingFactor(
    data_dict::Dict,
    component::Symbol;
    ic_gen::Function=initialConditionFunction,
)::Float64

    if component ∉ keys(COMPONENTS) || component ∈ [:stellar, :dark_matter, :black_hole, :Z_stellar]
        throw(ArgumentError("computeMassDensity: `component` can only be one of the gas elements \
        of `COMPONENTS` (see `./src/globals/globals.jl`), but I got :$(component)"))
    end

    ρ = computeMassDensity(data_dict, component; ic_gen)

    return computeClumpingFactor(ρ)

end

@doc raw"""
    computeEfficiencyFF(
        data_dict::Dict,
        component::Symbol;
        <keyword arguments>
    )::Vector{Float64}

Compute the star formation efficiency per free-fall time, according to the definition in eq. 1 of Krumholz et al. (2012),

```math
\epsilon_\mathrm{ff} = \frac{t_\mathrm{ff}}{t_\mathrm{dep}} \, .
```
where

```math
t_\mathrm{ff} = \sqrt{\frac{3 \, \pi}{32 \, G \, \rho}} \, ,
```
is the free-fall time, and

```math
t_\mathrm{dep} = \frac{M}{\dot{M}_\star} \, ,
```
is the depletion time. $M$ and $\rho$ are the mass and density of the target gas phase, and $\dot{M}_\star$ is the SFR.

!!! note

    For densities below the star formation threshold (see `THRESHOLD_DENSITY` in `./src/globals/globals.jl`), I will return NaN, since the star formation rate is not well defined in those cases.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component == :stellar
          * `:stellar` => ["RHOC", "GMAS", "GSFR"]
      + If `component` ∈ [:gas, :hydrogen, :helium]:
          * `:gas` => ["SFR ", "MASS", "RHO "]
      + If `component` == :Z_gas
          * `:gas` => ["SFR ", "MASS", "GZ  ", "RHO "]
      + If `component` == :dust_gas
          * `:gas` => ["SFR ", "MASS", "GDZ ", "RHO "]
      + If `component` ∈ [:ionized, :neutral]
          * `:gas` => ["SFR ", "MASS", "NH  ", "NHP ", "RHO "]
      + If `component` ∈ [:br_atomic, :br_molecular]
          * `:gas` => ["SFR ", "MASS", "NH  ", "NHP ", "PRES", "RHO "]
      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral, :ode_cold]
          * `:gas` => ["SFR ", "MASS", "NH  ", "NHP ", "FRAC", "RHO ", "GZ  ", "GDZ "]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]
          * `:gas` => ["SFR ", "MASS", "FRAC", "RHO "]
  - `component::Symbol`: Target component. It can only be one of the gas elements of [`COMPONENTS`](@ref).
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The star formation efficiency per free-fall time.

# References

M. R. Krumholz et al. (2012). *A UNIVERSAL, LOCAL STAR FORMATION LAW IN GALACTIC CLOUDS, NEARBY GALAXIES, HIGH-REDSHIFT DISKS, AND STARBURSTS*. The Astrophysical Journal, **745(1)**, 69. [doi:10.1088/0004-637X/745/1/69](https://doi.org/10.1088/0004-637X/745/1/69)

O. Agertz et al. (2013). *TOWARD A COMPLETE ACCOUNTING OF ENERGY AND MOMENTUM FROM STELLAR FEEDBACK IN GALAXY FORMATION SIMULATIONS*. The Astrophysical Journal, **770(1)**, 25. [doi:10.1088/0004-637x/770/1/25](https://doi.org/10.1088/0004-637x/770/1/25)

V. A. Semenov et al. (2016). *NONUNIVERSAL STAR FORMATION EFFICIENCY IN TURBULENT ISM*. The Astrophysical Journal, **826(2)**, 200. [doi:10.3847/0004-637x/826/2/200](https://doi.org/10.3847/0004-637x/826/2/200)
"""
function computeEfficiencyFF(
    data_dict::Dict,
    component::Symbol;
    ic_gen::Function=initialConditionFunction,
)::Vector{Float64}

    if component ∉ keys(COMPONENTS) || component ∈ [:dark_matter, :black_hole, :Z_stellar]
        throw(ArgumentError("computeMassDensity: `component` can only be one of the gas elements \
        of `COMPONENTS` or :stellar (see `./src/globals/globals.jl`), but I got :$(component)"))
    end

    if component == :stellar

        # Compute the ϵff of the progenitor
        densities = data_dict[:stellar]["RHOC"] * 1.0u"mp"
        masses    = data_dict[:stellar]["GMAS"]
        sfrs      = data_dict[:stellar]["GSFR"]

    else

        # The efficiency will be computed only for star forming gas cells
        # See the other method for computeEfficiencyFF
        densities = computeMassDensity(data_dict, component; ic_gen)
        masses    = computeMass(data_dict, component; ic_gen)
        sfrs      = data_dict[:gas]["SFR "]

    end

    return computeEfficiencyFF(densities, masses, sfrs)

end

"""
    computeMass(
        data_dict::Dict,
        component::Symbol;
        <keyword arguments>
    )::Vector{<:Unitful.Mass}

Compute the mass in each cell/particle of a given `component`.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:stellar, :dark_matter, :black_hole, :gas]
          * `component` => ["MASS"]
      + If `component` == :Z_stellar
          * `:stellar` => ["MASS", "GZ2 "]
      + If `component` == :dust_stellar
          * `:stellar` => ["MASS", "GDZ2"]
      + If `component` ∈ [:hydrogen, :helium]
          * `:gas` => ["MASS"]
      + If `component` == :Z_gas
          * `:gas` => ["MASS", "GZ  "]
      + If `component` == :dust_gas
          * `:gas` => ["MASS", "GDZ "]
      + If `component` ∈ [:ionized, :neutral]
          * `:gas` => ["MASS", "NH  ", "NHP "]
      + If `component` ∈ [:br_atomic, :br_molecular]
          * `:gas` => ["MASS", "NH  ", "NHP ", "PRES"]
      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral, :ode_cold]
          * `:gas` => ["MASS", "NH  ", "NHP ", "FRAC", "RHO ", "GZ  ", "GDZ ", "GMET"]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]
          * `:gas` => ["MASS", "FRAC", "RHO "]
  - `component::Symbol`: Target component. It can only be one of the elements of [`COMPONENTS`](@ref).
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The mass of `component` in each cell/particle.

# References

L. Blitz et al. (2006). *The Role of Pressure in GMC Formation II: The H2-Pressure Relation*. The Astrophysical Journal, **650(2)**, 933. [doi:10.1086/505417](https://doi.org/10.1086/505417)
"""
function computeMass(
    data_dict::Dict,
    component::Symbol;
    ic_gen::Function=initialConditionFunction,
)::Vector{<:Unitful.Mass}

    if component ∉ keys(COMPONENTS)
        throw(ArgumentError("computeMass: `component` can only be one of the elements of \
        `COMPONENTS` (see `./src/globals/globals.jl`), but I got :$(component)"))
    end

    if component ∈ (:gas, :stellar, :dark_matter, :black_hole)

        masses = data_dict[component]["MASS"]

    else

        fractions = computeFraction(data_dict, component; ic_gen)

        if isempty(fractions)

            masses = Unitful.Mass[]

        else

            if component ∈ (:Z_stellar, :dust_stellar)
                type = :stellar
            else
                type = :gas
            end

            masses = data_dict[type]["MASS"] .* fractions

        end

    end

    if isempty(masses)

        LOGGING[] && @warn("computeMass: I could not compute the masses of :$(component)")

        return Unitful.Mass[]

    end

    return masses

end

"""
    computeMassDensity(
        data_dict::Dict,
        component::Symbol;
        <keyword arguments>
    )::Vector{<:Unitful.Density}

Compute the mass density of a given gas `component` for each cell.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:gas, :hydrogen, :helium]:
          * `:gas` => ["MASS", "RHO "]
      + If `component` == :Z_gas
          * `:gas` => ["MASS", "GZ  ", "RHO "]
      + If `component` == :dust_gas
          * `:gas` => ["MASS", "GDZ ", "RHO "]
      + If `component` ∈ [:ionized, :neutral]
          * `:gas` => ["MASS", "NH  ", "NHP ", "RHO "]
      + If `component` ∈ [:br_atomic, :br_molecular]
          * `:gas` => ["MASS", "NH  ", "NHP ", "PRES", "RHO "]
      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral, :ode_cold]
          * `:gas` => ["MASS", "NH  ", "NHP ", "FRAC", "RHO ", "GZ  ", "GDZ ", "GMET"]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar:
          * `:gas` => ["MASS", "FRAC", "RHO "]
  - `component::Symbol`: Target component. It can only be one of the gas elements of [`COMPONENTS`](@ref).
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The mass density of `component` for each cell.

# References

L. Blitz et al. (2006). *The Role of Pressure in GMC Formation II: The H2-Pressure Relation*. The Astrophysical Journal, **650(2)**, 933. [doi:10.1086/505417](https://doi.org/10.1086/505417)
"""
function computeMassDensity(
    data_dict::Dict,
    component::Symbol;
    ic_gen::Function=initialConditionFunction,
)::Vector{<:Unitful.Density}

    if component ∉ keys(COMPONENTS) || component ∈ [:stellar, :dark_matter, :black_hole, :Z_stellar]
        throw(ArgumentError("computeMassDensity: `component` can only be one of the gas elements \
        of `COMPONENTS` (see `./src/globals/globals.jl`), but I got :$(component)"))
    end

    if component == :gas

        ρ = data_dict[:gas]["RHO "]

    else

        fractions = computeFraction(data_dict, component; ic_gen)

        if isempty(fractions)

            ρ = Unitful.Density[]

        else

            ρ = data_dict[:gas]["RHO "] .* fractions

        end

    end

    if isempty(ρ)

        (
            LOGGING[] &&
            @warn("computeMassDensity: I could not compute the mass densities of :$(component)")
        )

        return Unitful.Density[]

    end

    return ρ

end

"""
    computeNumberDensity(
        data_dict::Dict,
        component::Symbol;
        <keyword arguments>
    )::Vector{<:NumberDensity}

Compute the number density of a given gas `component` for each cell.

!!! note

    What number density means changes depending on the `component`, see the comments in the code.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:gas, :hydrogen, :helium]:
          * `:gas` => ["MASS", "RHO "]
      + If `component` == :Z_gas
          * `:gas` => ["MASS", "GZ  ", "RHO "]
      + If `component` == :dust_gas
          * `:gas` => ["MASS", "GDZ ", "RHO "]
      + If `component` ∈ [:ionized, :neutral]
          * `:gas` => ["MASS", "NH  ", "NHP ", "RHO "]
      + If `component` ∈ [:br_atomic, :br_molecular]
          * `:gas` => ["MASS", "NH  ", "NHP ", "PRES", "RHO "]
      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral, :ode_cold]
          * `:gas` => ["MASS", "NH  ", "NHP ", "FRAC", "RHO ", "GZ  ", "GDZ ", "GMET"]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]
          * `:gas` => ["MASS", "FRAC", "RHO "]
  - `component::Symbol`: Target component. It can only be one of the gas elements of [`COMPONENTS`](@ref).
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The number density of `component` for each cell.

# References

L. Blitz et al. (2006). *The Role of Pressure in GMC Formation II: The H2-Pressure Relation*. The Astrophysical Journal, **650(2)**, 933. [doi:10.1086/505417](https://doi.org/10.1086/505417)
"""
function computeNumberDensity(
    data_dict::Dict,
    component::Symbol;
    ic_gen::Function=initialConditionFunction,
)::Vector{<:NumberDensity}

    if component ∈ [:helium, :br_molecular, :ode_molecular, :ode_molecular_stellar]

        ############################################################################################
        # Number density as the amount of elements (atoms/molecules) per unit volume
        ############################################################################################

        ρ = computeMassDensity(data_dict, component; ic_gen)

        n = ρ / (2.0 * Unitful.mp)

    else

        ############################################################################################
        # Number density as the mass density in units of proton mass per unit volume
        ############################################################################################

        ρ = computeMassDensity(data_dict, component; ic_gen)

        n = ρ / Unitful.mp

    end

    if isempty(n)

        (
            LOGGING[] &&
            @warn("computeNumberDensity: I could not compute the number densities of :$(component)")
        )

        return NumberDensity[]

    end

    return n

end

"""
    computeNumber(
        data_dict::Dict,
        component::Symbol;
        <keyword arguments>
    )::Vector{Float64}

Compute the number of a given `component`.

!!! note

    What number means changes depending on the `component`, see the comments in the code.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `component`:

      + If `component` ∈ [:stellar, :dark_matter, :black_hole, :gas]
          * `component` => ["MASS"]
      + If `component` ∈ (:Z_stellar, :dust_stellar)
          * `:stellar` => ["MASS"]
      + If `component` ∈ [:hydrogen, :helium]
          * `:gas` => ["MASS"]
      + If `component` == :Z_gas
          * `:gas` => ["MASS", "GZ  "]
      + If `component` == :dust_gas
          * `:gas` => ["MASS", "GDZ "]
      + If `component` ∈ [:ionized, :neutral]
          * `:gas` => ["MASS", "NH  ", "NHP "]
      + If `component` ∈ [:br_atomic, :br_molecular]
          * `:gas` => ["MASS", "NH  ", "NHP ", "PRES"]
      + If `component` ∈ [:ode_ionized, :ode_atomic, :ode_metals, :ode_dust, :ode_neutral, :ode_cold]
          * `:gas` => ["MASS", "NH  ", "NHP ", "FRAC", "RHO ", "GZ  ", "GDZ ", "GMET"]
      + If `component` ∈ [:ode_molecular, :ode_stellar, :ode_molecular_stellar]
          * `:gas` => ["MASS", "FRAC", "RHO "]
  - `component::Symbol`: Target component. It can only be one of the elements of [`COMPONENTS`](@ref).
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - The number of `component`.

# References

L. Blitz et al. (2006). *The Role of Pressure in GMC Formation II: The H2-Pressure Relation*. The Astrophysical Journal, **650(2)**, 933. [doi:10.1086/505417](https://doi.org/10.1086/505417)
"""
function computeNumber(
    data_dict::Dict,
    component::Symbol;
    ic_gen::Function=initialConditionFunction,
)::Vector{Float64}

    if component ∉ keys(COMPONENTS)
        throw(ArgumentError("computeNumber: `component` can only be one of the elements of \
        `COMPONENTS` (see `./src/globals/globals.jl`), but I got :$(component)"))
    end

    if component ∈ (:stellar, :dark_matter, :black_hole, :gas)

        ############################################################################################
        # Number as the amount of particles
        ############################################################################################

        N = [lenght(data_dict[component]["MASS"])]

    elseif component ∈ (:Z_stellar, :dust_stellar)

        ############################################################################################
        # Number as the amount of particles
        ############################################################################################

        N = [lenght(data_dict[:stellar]["MASS"])]

    elseif component ∈ (:helium, :br_molecular, :ode_molecular, :ode_molecular_stellar)

        ############################################################################################
        # Number as the amount of elements (atoms/molecules) in each cell
        ############################################################################################

        M = computeMass(data_dict, component; ic_gen)

        N = uconvert.(Unitful.NoUnits, M / (2.0 * Unitful.mp))

    else

        ############################################################################################
        # Number as the mass in units of proton mass
        ############################################################################################

        M = computeMass(data_dict, component; ic_gen)

        N = uconvert.(Unitful.NoUnits, M / Unitful.mp)

    end

    if isempty(N)

        LOGGING[] && @warn("computeNumber: I could not compute the numbers of :$(component)")

        return Int64[]

    end

    return N

end

"""
    computeVirialAccretion(
        present_dd::Dict,
        past_dd::Dict;
        <keyword arguments>
    )::NTuple{3,Unitful.Mass}

Compute the inflow, outflow, or net gain of mass for a given halo virial radius (``R_{200}``), between two snapshots.

# Arguments

  - `present_dd::Dict`: Data dictionary, for the present snapshot (see [`makeDataDict`](@ref) for the canonical description).
    This function requires the following blocks to be present for every cell/particle that you want to be taken into account:

      + `cell/particle type` => ["POS ", "ID  ", "MASS"]
      + `:group`             => ["G_R_Crit200", "G_Nsubs", "G_Pos"]
      + `:subhalo`           => ["S_Pos"]
      + `:tracer`            => ["PAID", "TRID"]
  - `past_dd::Dict`: Data dictionary, for the past snapshot (see [`makeDataDict`](@ref) for the canonical description).
    This function requires the following blocks to be present for every cell/particle that you want to be taken into account:

      + `cell/particle type` => ["POS ", "ID  ", "MASS"]
      + `:group`             => ["G_R_Crit200", "G_Nsubs", "G_Pos"]
      + `:subhalo`           => ["S_Pos"]
      + `:tracer`            => ["PAID", "TRID"]
  - `component::Symbol`: Component to compute the accreted mass for. The options are:

      + `:dark_matter` -> Dark matter.
      + `:black_hole`  -> Black holes.
      + `:gas`         -> Gas.
      + `:stellar`     -> Stars.
  - `halo_idx::Int=1`: Index of the target halo (FoF group). Starts at 1.
  - `tracers::Bool=false`: Whether to compute the accretion using tracer particles (true) or the actual component particles (false).

# Returns

  - A tuple with three elements:

      + The net increase in mass.
      + The inflow mass.
      + The outflow mass.
"""
function computeVirialAccretion(
    present_dd::Dict,
    past_dd::Dict,
    component::Symbol;
    halo_idx::Int=1,
    tracers::Bool=false,
)::NTuple{3,Unitful.Mass}

    (
        component ∈ [:dark_matter, :black_hole, :gas, :stellar] ||
        throw(ArgumentError("computeVirialAccretion: `component` can only be :dark_matter, \
        :black_hole, :gas or :stellar, but I got :$(component)"))
    )

    # Find the IDs of the cells/particles of `component` inside R200 in the present snapshot
    present_ids = idWithinR200(present_dd, component; halo_idx)

    # Find the IDs of the cells/particles of `component` inside R200 in the past snapshot
    past_ids = idWithinR200(past_dd, component; halo_idx)

    # Filter out IDs of cells/particles of `component` that are new to the present snapshot
    # i.e., filter out created particles
    filterExistIDs!(past_dd, component, present_ids)

    # Filter out IDs of cells/particles of `component` that are unique to the past snapshot
    # i.e., filter out destroyed particles
    filterExistIDs!(present_dd, component, past_ids)

    # Find the IDs of the cells/particles of `component` that are inside R200 now, but were outside R200 in the past
    inflow_ids = setdiff(present_ids, past_ids)

    # Find the IDs of the cells/particles of `component` that were inside R200 in the past, but are now outside R200
    outflow_ids = setdiff(past_ids, present_ids)

    # Compute the inflow mass
    inflow_mass = idMass!(present_dd, component, inflow_ids; tracers)

    # Compute the outflow mass
    outflow_mass = idMass!(present_dd, component, outflow_ids; tracers)

    # Compute the net mass
    net_mass_increase = inflow_mass - outflow_mass

    return net_mass_increase, inflow_mass, outflow_mass

end

"""
    computeDiskAccretion(
        present_dd::Dict,
        past_dd::Dict;
        <keyword arguments>
    )::NTuple{3,Unitful.Mass}

Compute the inflow, outflow, or net gain of mass for a given galactic disk, between two snapshots.

!!! note

    It is assumed that the center of the disk is the origin.

# Arguments

  - `present_dd::Dict`: Data dictionary, for the present snapshot (see [`makeDataDict`](@ref) for the canonical description).
    This function requires the following blocks to be present for every cell/particle that you want to be taken into account:

      + `cell/particle type` => ["POS ", "ID  ", "MASS"]
      + `:group`             => ["G_R_Crit200", "G_Nsubs", "G_Pos"]
      + `:subhalo`           => ["S_Pos"]
      + `:tracer`            => ["PAID", "TRID"]
  - `past_dd::Dict`: Data dictionary, for the past snapshot (see [`makeDataDict`](@ref) for the canonical description).
    This function requires the following blocks to be present for every cell/particle that you want to be taken into account:

      + `cell/particle type` => ["POS ", "ID  ", "MASS"]
      + `:group`             => ["G_R_Crit200", "G_Nsubs", "G_Pos"]
      + `:subhalo`           => ["S_Pos"]
      + `:tracer`            => ["PAID", "TRID"]
  - `component::Symbol`: Component to compute the accreted mass for. The options are:

      + `:dark_matter` -> Dark matter.
      + `:black_hole`  -> Black holes.
      + `:gas`         -> Gas.
      + `:stellar`     -> Stars.
  - `max_r::Unitful.Length=DISK_R[]`: Radius of the disk.
  - `max_z::Unitful.Length=5.0u"kpc"`: Half height of the disk.
  - `tracers::Bool=false`: Whether to compute the accretion using tracer particles (true) or the actual component particles (false).

# Returns

  - A tuple with three elements:

      + The net increase in mass.
      + The inflow mass.
      + The outflow mass.
"""
function computeDiskAccretion(
    present_dd::Dict,
    past_dd::Dict,
    component::Symbol;
    max_r::Unitful.Length=DISK_R[],
    max_z::Unitful.Length=5.0u"kpc",
    tracers::Bool=false,
)::NTuple{3,Unitful.Mass}

    (
        component ∈ [:dark_matter, :black_hole, :gas, :stellar] ||
        throw(ArgumentError("computeDiskAccretion: `component` can only be :dark_matter, \
        :black_hole, :gas or :stellar, but I got :$(component)"))
    )

    # Find the IDs of the cells/particles of `component` inside R200 in the present snapshot
    present_ids = idWithinDisk(present_dd, component, max_r, max_z, :zero)

    # Find the IDs of the cells/particles of `component` inside R200 in the past snapshot
    past_ids = idWithinDisk(past_dd, component, max_r, max_z, :zero)

    # Filter out IDs of cells/particles of `component` that are new to the present snapshot
    # i.e., filter out created particles
    filterExistIDs!(past_dd, component, present_ids)

    # Filter out IDs of cells/particles of `component` that are unique to the past snapshot
    # i.e., filter out destroyed particles
    filterExistIDs!(present_dd, component, past_ids)

    # Find the IDs of the cells/particles of `component` that are inside R200 now, but were outside R200 in the past
    inflow_ids = setdiff(present_ids, past_ids)

    # Find the IDs of the cells/particles of `component` that were inside R200 in the past, but are now outside R200
    outflow_ids = setdiff(past_ids, present_ids)

    # Compute the inflow mass
    inflow_mass = idMass!(present_dd, component, inflow_ids; tracers)

    # Compute the outflow mass
    outflow_mass = idMass!(present_dd, component, outflow_ids; tracers)

    # Compute the net mass
    net_mass_increase = inflow_mass - outflow_mass

    return net_mass_increase, inflow_mass, outflow_mass

end

"""
    computeElementMass(
        data_dict::Dict,
        type::Symbol,
        element::Symbol,
    )::Vector{<:Unitful.Mass}

Compute the total mass of `element` in each cell/particle.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `type`:

      + If `type` == :stellar:
          * `:stellar` => ["MASS", "GME2"]
      + If `type` == :gas:
          * `:gas` => ["MASS", "GMET"]
  - `type::Symbol`: For which cell/particle type the mass will be calculated. The possibilities are `:stellar` and `:gas`.
  - `element::Symbol`: Target element. The possibilities are the keys of [`ELEMENT_INDEX`](@ref).

# Returns

  - The total mass of `element` in each cell/particle.
"""
function computeElementMass(
    data_dict::Dict,
    type::Symbol,
    element::Symbol,
)::Vector{<:Unitful.Mass}

    (
        haskey(ELEMENT_INDEX, element) ||
        throw(ArgumentError("computeElementMass: :$(element) is not a tracked element, \
        the options are the keys of `ELEMENT_INDEX`, see `./src/globals/arepo.jl`"))
    )

    if type == :gas

        block = "GMET"

    elseif type == :stellar

        block = "GME2"

    else

        throw(ArgumentError("computeElementMass: `type` can only be :stellar or :gas, \
        but I got :$(type)"))

    end

    Z = data_dict[type][block]
    M = data_dict[type]["MASS"]

    if any(isempty, [Z, M])

        (
            LOGGING[] &&
            @warn("computeElementMass: I could not compute the masses of :$(element). \
            The metallicities or masses are empty")
        )

        masses = Unitful.Mass[]

    else

        Ze = setPositive(Z[ELEMENT_INDEX[element], :])

        masses = Ze .* M

    end

    return masses

end

@doc raw"""
    computeAbundance(
        data_dict::Dict,
        type::Symbol,
        element::Symbol;
        <keyword arguments>
    )::Vector{Float64}

Compute the abundance of a given element in each cell/particle. The abundance is defined as $n_X / n_H$ where $n_X$ is the number of atoms of element $X$ and $n_H$ the number of hydrogen atoms.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `type`:

      + If `type` == :stellar:
          * `:stellar` => ["MASS", "GME2"]
      + If `type` == :gas:
          * `:gas` => ["MASS", "GMET"]
  - `type::Symbol`: For which cell/particle type the abundance will be calculated. The possibilities are `:stellar` and `:gas`.
  - `element::Symbol`: Target element. The possibilities are the keys of [`ELEMENT_INDEX`](@ref).
  - `solar::Bool=false`: If the result will be normalized to the solar abundance.

# Returns

  - The abundance of `element` in each cell/particle.
"""
function computeAbundance(
    data_dict::Dict,
    type::Symbol,
    element::Symbol;
    solar::Bool=false,
)::Vector{Float64}

    element_mass = computeElementMass(data_dict, type, element)
    hydrogen_mass = computeElementMass(data_dict, type, :H)

    if any(isempty, [element_mass, hydrogen_mass])

        LOGGING[] && @warn("computeAbundance: I could not compute the abundance of :$(element)")

        return Float64[]

    end

    # Compute the number of atoms
    n_X = element_mass ./ ATOMIC_WEIGHTS[element]
    n_H = hydrogen_mass ./ ATOMIC_WEIGHTS[:H]

    # Compute the relative abundance of `element`
    abundances = uconvert.(Unitful.NoUnits, n_X ./ n_H)

    return abundances ./ (solar ? exp10(SOLAR_ABUNDANCE[element] - 12.0) : 1.0)

end

@doc raw"""
    computeGlobalAbundance(
        data_dict::Dict,
        type::Symbol,
        element::Symbol;
        <keyword arguments>
    )::Float64

Compute the total abundance of a given element, as $n_X / n_H$ where $n_X$ is the number of atoms of element $X$ and $n_H$ the number of hydrogen atoms.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
    This function requires the following blocks to be present, depending on the value of `type`:

      + If `type` == :stellar:
          * `:stellar` => ["MASS", "GME2"]
      + If `type` == :gas:
          * `:gas` => ["MASS", "GMET"]
  - `type::Symbol`: For which cell/particle type the abundance will be calculated. The possibilities are `:stellar` and `:gas`.
  - `element::Symbol`: Target element. The possibilities are the keys of [`ELEMENT_INDEX`](@ref).
  - `solar::Bool=false`: If the result will be normalized to the solar abundance or not.

# Returns

  - The total abundance of `element`.
"""
function computeGlobalAbundance(
    data_dict::Dict,
    type::Symbol,
    element::Symbol;
    solar::Bool=false,
)::Float64

    metal_mass = sum(computeElementMass(data_dict, type, element); init=0.0u"Msun")
    hydrogen_mass = sum(computeElementMass(data_dict, type, :H); init=0.0u"Msun")

    (
        !iszero(hydrogen_mass) ||
        throw(ArgumentError("computeGlobalAbundance: I got 0 for the mass of hydrogen. \
        This should not be possible!"))
    )

    # Compute the number of atoms
    n_X = metal_mass / ATOMIC_WEIGHTS[element]
    n_H = hydrogen_mass / ATOMIC_WEIGHTS[:H]

    # Compute the relative abundance of `element`
    abundance = uconvert(Unitful.NoUnits, n_X / n_H)

    return abundance / (solar ? exp10(SOLAR_ABUNDANCE[element] - 12.0) : 1.0)

end

"""
    quantity3DProjection(
        data_dict::Dict,
        grid::CubicGrid,
        quantity::Symbol,
        field_type::Symbol;
        <keyword arguments>
    )::Union{Array{Float64,3},Tuple{Array{Float64,3},Array{Int}}}

Project a `quantity` field into a given 3D grid.

!!! note

    If the source of the field are particles, a simple 3D histogram is used. If they are Voronoi cells instead, the value of the closest cell to the voxel is used.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
  - `grid::CubicGrid`: Cubic grid.
  - `quantity::Symbol`: Target quantity. It can be any quantity valid for [`scatterQty`](@ref), as long as it has a well defined cell/particle type (see [`QTY_REGISTRY`](@ref)).
  - `field_type::Symbol`: If the field is made up of `:particles` or Voronoi `:cells`.
  - `scale_by_volume::Bool=true`: If `quantity` is extensive (e.g. a mass), this should be set to true, so the values are correctly scaled to the voxel volume.
  - `empty_nan::Bool=true`: If NaN will be put into empty bins, 0 is used otherwise.
  - `density::Union{Unitful.Units,Nothing}=nothing`: Target length unit for the density. Set it to `nothing` if you want the values of `quantity` instead of the volume densities of `quantity`.
  - `log::Bool=true`: Set it to true to apply ``\\log_{10}`` to the final values.
  - `return_idxs::Bool=false`: If the indices of the closest cells to each voxel will be returned as the second element of the output tuple.
  - `filter_function::Function=filterNothing`: Filter function to be applied to `data_dict` before any other computation. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - A tuple with two elements (if `return_idxs` is true):

      + A 3D tensor with the target value at each bin of the 3D grid (always returned).
      + A vector with the index of the closest cell to each voxel. The result of `nn()` from [NearestNeighbors](https://github.com/KristofferC/NearestNeighbors.jl)) (only returned if `return_idxs` is true).
"""
function quantity3DProjection(
    data_dict::Dict,
    grid::CubicGrid,
    quantity::Symbol,
    field_type::Symbol;
    scale_by_volume::Bool=true,
    empty_nan::Bool=true,
    density::Union{Unitful.Units,Nothing}=nothing,
    log::Bool=true,
    return_idxs::Bool=false,
    filter_function::Function=filterNothing,
    ic_gen::Function=initialConditionFunction,
)::Union{Array{Float64,3},Tuple{Array{Float64,3},Array{Int}}}

    if field_type == :cells

        # Get the cell/particle type
        cp_type = QTY_REGISTRY[quantity].cp_type

        if isnothing(cp_type)
            throw(ArgumentError("quantity3DProjection: `quantity` = $(quantity) has cell/particle \
            type `nothing`. It is not a valid quantity"))
        end

        # Load the cell/particle positions
        positions = data_dict[cp_type]["POS "]

        if isempty(positions)

            LOGGING[] && @warn("quantity3DProjection: The positions are missing")

            if return_idxs
                if empty_nan
                    return fill(NaN, grid.n_bins), Int[]
                else
                    return zeros(grid.n_bins), Int[]
                end
            else
                if empty_nan
                    return fill(NaN, grid.n_bins)
                else
                    return zeros(grid.n_bins)
                end
            end

        end

        # Set an arbitrary length scale
        l_unit = u"kpc"

        # Compute the tree for a nearest neighbor search
        kdtree = KDTree(ustrip.(l_unit, positions))

        # Reshape the grid to conform to the way `nn` expect the matrix to be structured
        physical_grid = gridToJuliaMatrix(grid, l_unit)

        # Allocate the array for the indices of the nearest neighbors
        nn_idxs = allocateArray(Int, (grid.n_voxels,))

        # Compute the threshold for batching the nearest neighbor search,
        # as a 1% of the free physical memory
        threshold = memoryThreshold(0.01)

        # Find the nearest cell to each voxel
        if sizeof(nn_idxs) > threshold

            # batch_size = floor(Int, threshold / sizeof(Int))
            batch_size = floor(Int, threshold / sizeof(Int))

            # Batched computation
            i = 1
            while i <= grid.n_voxels

                j = min(i + batch_size - 1, grid.n_voxels)

                pg_batch = @view physical_grid[:, i:j]

                idxs_batch, _ = nn(kdtree, pg_batch)

                @inbounds nn_idxs[i:j] .= idxs_batch

                i = j + 1

            end

        else

            # Single batch
            nn_idxs, _ = nn(kdtree, physical_grid)

        end

    elseif field_type == :particles

        nn_idxs = Int[]

    else

        throw(ArgumentError("quantity3DProjection: The argument `field_type` must be :cells or \
        :particles, but I got :$(field_type)"))

    end

    return quantity3DProjection(
        data_dict,
        grid,
        quantity,
        nn_idxs;
        scale_by_volume,
        empty_nan,
        density,
        log,
        return_idxs,
        filter_function,
        ic_gen,
    )

end

"""
    quantity3DProjection(
        data_dict::Dict,
        grid::CubicGrid,
        quantity::Symbol,
        nn_idxs::Array{Int};
        <keyword arguments>
    )::Union{Array{Float64,3},Tuple{Array{Float64,3},Array{Int}}}

Project a `quantity` field into a given 3D grid.

!!! note

    If the source of the field are particles, a simple 3D histogram is used. If they are Voronoi cells instead, the value of the closest cell to the voxel is used.

!!! note

    Filter functions are applied by setting the value of `quantity` to 0 for the cells/particles that do not pass the filter, so they will not contribute to the final values of the grid (this is the correct way to apply filters to Voronoi cells before rasterizing). In this way this method does not distinguish between filtered out cell/particles and ones with a 0 value for `quantity`. `empty_nan` = true will set to NaN all 0, regardless of origin.

# Arguments

  - `data_dict::Dict`: Data dictionary. See [`makeDataDict`](@ref) for a canonical description.
  - `grid::CubicGrid`: Cubic grid.
  - `quantity::Symbol`: Target quantity. It can be any quantity valid for [`scatterQty`](@ref), as long as it has a well defined cell/particle type (see [`QTY_REGISTRY`](@ref)).
  - `nn_idxs::Array{Int}`: A vector with the index of the closest cell to each voxel (the result of `nn()` from [NearestNeighbors](https://github.com/KristofferC/NearestNeighbors.jl)). If empty, it is assumed that the field is made up of particles.
  - `scale_by_volume::Bool=true`: If `quantity` is extensive (e.g. a mass), this should be set to true, so the values are correctly scaled to the voxel volume.
  - `empty_nan::Bool=true`: If NaN will be put into empty bins, 0 is used otherwise.
  - `density::Union{Unitful.Units,Nothing}=nothing`: Target length unit for the density. Set it to `nothing` if you want the values of `quantity` instead of the volume densities of `quantity`.
  - `log::Bool=true`: Set it to true to apply ``\\log_{10}`` to the final values.
  - `return_idxs::Bool=false`: If the indices of the closest cells to each voxel will be returned as the second element of the output tuple.
  - `filter_function::Function=filterNothing`: Set to 0 the value of `quantity` for the cells/particles that do not pass the `filter_function`. See the required signature and examples in `./src/analysis/filters.jl`.
  - `ic_gen::Function=initialConditionFunction`: Function that generates a initial condition function for each of the ode components. It must have the signature `ic_gen(data_dict::Dict, component::Symbol)::Union{Function,Nothing}`. See [`initialConditionFunction`](@ref) for an example. This keyword argument is only relevant if the target quantity is derived from one of the ode components (e.g. :ode_atomic_fraction).

# Returns

  - A tuple with two elements (if `return_idxs` is true):

      + A 3D tensor with the target value at each bin of the 3D grid (always returned).
      + A vector with the index of the closest cell to each voxel. The result of `nn()` from [NearestNeighbors](https://github.com/KristofferC/NearestNeighbors.jl)) (only returned if `return_idxs` is true).
"""
function quantity3DProjection(
    data_dict::Dict,
    grid::CubicGrid,
    quantity::Symbol,
    nn_idxs::Array{Int};
    scale_by_volume::Bool=true,
    empty_nan::Bool=true,
    density::Union{Unitful.Units,Nothing}=nothing,
    log::Bool=true,
    return_idxs::Bool=false,
    filter_function::Function=filterNothing,
    ic_gen::Function=initialConditionFunction,
)::Union{Array{Float64,3},Tuple{Array{Float64,3},Array{Int}}}

    # Get the cell/particle type
    cp_type = QTY_REGISTRY[quantity].cp_type

    if isnothing(cp_type)
        throw(ArgumentError("quantity3DProjection: `quantity` = $(quantity) has cell/particle \
        type `nothing`. It is not a valid quantity"))
    end

    # Load the quantity unit
    qty_unit = QTY_REGISTRY[quantity].unit

    # Compute the values of the target quantity
    qty_values = ustrip.(qty_unit, scatterQty(data_dict, quantity; ic_gen))

    # Set to 0 the value of `quantity` for all cells/particles that do not pass the filter
    if filter_function != filterNothing
        qty_values .*= Float64.(filter_function(data_dict)[cp_type])
    end

    if isempty(qty_values)

        LOGGING[] && @warn("quantity3DProjection: The data for $(quantity) is missing")

        if return_idxs
            if empty_nan
                return fill(NaN, grid.n_bins), Int[]
            else
                return zeros(grid.n_bins), Int[]
            end
        else
            if empty_nan
                return fill(NaN, grid.n_bins)
            else
                return zeros(grid.n_bins)
            end
        end

    end

    if !isempty(nn_idxs)

        (
            (length(nn_idxs) == grid.n_voxels) ||
            throw(ArgumentError("quantity3DProjection: The argument `nn_idxs` should have as many \
            elements as `grid` has bins, but I got length(nn_idxs) = $(length(nn_idxs)) != \
            grid.n_voxels = $(grid.n_voxels) "))
        )

        # Scale the values by the voxel/cell volume quotient
        if scale_by_volume

            # Compute the volume of each cell
            cell_volumes = data_dict[cp_type]["MASS"] ./ data_dict[cp_type]["RHO "]

            volume_factor = uconvert.(Unitful.NoUnits, grid.bin_size_3D ./ cell_volumes)

            qty_values .*= volume_factor

        end

        voxel_values = allocateArray(Float64, grid.n_bins; fill=0.0)
        Threads.@threads for i in eachindex(voxel_values)
            voxel_values[i] = qty_values[nn_idxs[i]]
        end

        # Set bins with a value of 0 to NaN
        empty_nan && replace!(x -> iszero(x) ? NaN : x, voxel_values)

        field_type = :cells

    else

        # Load the cell/particle positions
        positions = data_dict[cp_type]["POS "]

        if isempty(positions)

            LOGGING[] && @warn("quantity3DProjection: The positions are missing")

            if return_idxs
                if empty_nan
                    return fill(NaN, grid.n_bins), Int[]
                else
                    return zeros(grid.n_bins), Int[]
                end
            else
                if empty_nan
                    return fill(NaN, grid.n_bins)
                else
                    return zeros(grid.n_bins)
                end
            end

        end

        voxel_values = histogram3D(positions, qty_values, grid; empty_nan)

        empty_nan && replace!(x -> iszero(x) ? NaN : x, voxel_values)

        field_type = :particles

    end

    if !isnothing(density)
        # For comological simulations with comoving units, correct
        # the density so it is always in physical units
        if !PHYSICAL_UNITS[] && data_dict[:sim_data].cosmological
            # Correction factor for the volume
            # V [physical units] = V [comoving units] * a0^3
            physical_factor = data_dict[:snap_data].scale_factor^3
        else
            physical_factor = 1.0
        end

        voxel_volume = ustrip(density^3, grid.bin_size_3D) * physical_factor

        voxel_values ./= voxel_volume
    end

    # Apply log10 to enhance the contrast
    if log
        voxel_values .= log10.(voxel_values)
    end

    if LOGGING[]

        vv = copyArray(voxel_values)

        if log
            title = "log₁₀($(quantity) [$(qty_unit)]) "
        else
            title = "$(quantity) [$(qty_unit)] "
        end

        @info(
            "\nQuantity range - $(title) \
            \n  Simulation: $(basename(data_dict[:sim_data].path)) \
            \n  Snapshot:   $(data_dict[:snap_data].global_index) \
            \n  Field type: $(field_type) \
            \n  Min - Max:  $(nanextrema(voxel_values)) \
            \n  Mean:       $(nanmean(voxel_values)) \
            \n  Median:     $(nanmedian!(vv))"
        )

    end

    if return_idxs
        return voxel_values, nn_idxs
    end

    return voxel_values

end

"""
    schreiber2015MS(Mstar::Unitful.Mass, z::Float64)::Measurements.Measurement{Float64}

Compute the sSFR of main-sequence galaxies as a function of stellar mass and redshift, from Schreiber et al. (2015) (Equation 9).

# Arguments

  - `Mstar::Unitful.Mass`: Stellar mass of the galaxy.
  - `z::Float64`: Redshift of the galaxy.

# Returns

  - The ``\\log_{10} \\, \\mathrm{sSFR \\, [yr^{-1}]}``, specific star formation rate of the galaxy.

# References

C. Schreiber et al. (2015). *The Herschel view of the dominant mode of galaxy growth from z = 4 to the present day*. Astronomy and Astrophysics, **575**, A74. [doi:10.1051/0004-6361/201425017](https://doi.org/10.1051/0004-6361/201425017)
"""
function schreiber2015MS(Mstar::Unitful.Mass, z::Float64)::Measurements.Measurement{Float64}

    m_star = ustrip(u"Msun", Mstar)

    r = log10(1.0 + z)
    m = log10(m_star / 1.0e9)

    # Eq. 9 of Schreiber et al. (2015)
    x2 = max(0.0, m - SCHREIBER2015_m1 - SCHREIBER2015_a2 * r)^2

    return -9.0 - SCHREIBER2015_m0 + SCHREIBER2015_a0 * r - SCHREIBER2015_a1 * x2

end

"""
    lee2015MS(Mstar::Unitful.Mass, z::Float64)::Measurements.Measurement{Float64}

Compute the sSFR of main-sequence galaxies as a function of stellar mass and redshift, from Lee et al. (2015) ( Equation 2).

# Arguments

  - `Mstar::Unitful.Mass`: Stellar mass of the galaxy.
  - `z::Float64`: Redshift of the galaxy.

# Returns

  - The ``\\log_{10} \\, \\mathrm{sSFR \\, [yr^{-1}]}``, specific star formation rate of the galaxy.

# References

N. Lee et al. (2015). *A TURNOVER IN THE GALAXY MAIN SEQUENCE OF STAR FORMATION AT M* ~ 10^10 M☉ FOR REDSHIFTS z < 1.3*. The Astrophysical Journal, **801(2)**, 80. [doi:10.1088/0004-637X/801/2/80](https://doi.org/10.1088/0004-637X/801/2/80)
"""
function lee2015MS(Mstar::Unitful.Mass, z::Float64)::Measurements.Measurement{Float64}

    S0, M0, γ = LEE2015_PARAMETERS(z)

    m_star = ustrip(u"Msun", Mstar)

    M = log10(m_star)

    # Eq. 2 of Lee et al. (2015)
    S = S0 - log10(1.0 + (exp10(M) / exp10(M0))^(-γ))

    return S - M

end

"""
    scoville2016fH2(
        Mstar::Unitful.Mass,
        z::Float64,
        SFR::Unitful.MassFlow;
        <keyword arguments>
    )::Measurement{Float64}

Compute the gas mass fraction as a function of stellar mass, redshift, and sSFR, from Scoville et al. (2016) (Equation 1).

# Arguments

  - `Mstar::Unitful.Mass`: Stellar mass of the galaxy.
  - `z::Float64`: Redshift of the galaxy.
  - `SFR::Unitful.MassFlow`: Star formation rate of the galaxy.
  - `main_sequence::Function=lee2015MS`: Function that gives the `\\log_{10} \\, \\mathrm{sSFR \\, [yr^{-1}]}`` of main-sequence galaxies as a function of stellar mass and redshift. Its signature should be `main_sequence(Mstar::Unitful.Mass, z::Float64)::Float64`.

# Returns

  - The gas mass fraction of the galaxy.

# References

N. Scoville et al. (2016). *ISM MASSES AND THE STAR FORMATION LAW AT Z = 1 TO 6: ALMA OBSERVATIONS OF DUST CONTINUUM IN 145 GALAXIES IN THE COSMOS SURVEY FIELD*. The Astrophysical Journal, **820(2)**, 83. [doi:10.3847/0004-637X/820/2/83](https://doi.org/10.3847/0004-637X/820/2/83)
"""
function scoville2016fH2(
    Mstar::Unitful.Mass,
    z::Float64,
    SFR::Unitful.MassFlow;
    main_sequence::Function=lee2015MS,
)::Measurement{Float64}

    m_scoville = (ustrip(u"Msun", Mstar) / 1.0e11)^SCOVILLE2016_α1
    z_scoville = ((1.0 + z) / 3.0)^SCOVILLE2016_α2

    sSFR   = ustrip(u"yr^-1", SFR / Mstar)
    sSFRms = exp10(main_sequence(Mstar, z))

    sSFR_scoville = (sSFR / sSFRms)^SCOVILLE2016_α3

    # Eq. 1 of Scoville et al. (2016)
    fH2 = SCOVILLE2016_α0 * m_scoville * z_scoville * sSFR_scoville

    return fH2

end

@doc raw"""
    dynamicalEquilibriumPressure(
        Σ_gas::Number,
        Σ_star::Number,
        R_star::Unitful.Length;
        <keyword arguments>
    )::Number

Compute the dynamical equilibrium pressure of the ISM, ``P_\mathrm{DE}``.

It follows Sun et al. (2020a, Eqs. 12 and 13) and Sun et al. (2023, Eq. 1),

```math
P_\mathrm{DE} = \frac{\pi G}{2} \, \Sigma_\mathrm{gas}^2 + \Sigma_\mathrm{gas} \sqrt{2 G \rho_\star} \, \sigma_z \, ,
```

where the first term is the weight of the gas under its own gravity, and the second its weight under the gravity of the stars. ``\rho_\star`` is the stellar density at the midplane,

```math
\rho_\star = \frac{\Sigma_\star}{4 H_\star} = \frac{\Sigma_\star}{f_\rho \, R_\star} \, ,
```

which assumes an isothermal vertical profile, ``\rho_\star(z) \propto \mathrm{sech}^2(z / 2 H_\star)`` (van der Kruit 1988), and a fixed flattening of the stellar disc, ``R_\star / H_\star = 7.3`` (Kregel et al. 2002), so ``f_\rho = 4 / 7.3 \approx 0.54``. Dark matter is neglected, and the gas disc is assumed much thinner than the stellar disc.

# Arguments

  - `Σ_gas::Number`: Surface density of the neutral gas (atomic + molecular, including helium).
  - `Σ_star::Number`: Stellar surface density.
  - `R_star::Unitful.Length`: Scale length of the stellar disc (see [`stellarScaleLength`](@ref)).
  - `σ_z::Unitful.Velocity=11.0u"km/s"`: Vertical velocity dispersion of the gas. The default is the value used by Sun et al. (2023), following Ostriker et al. (2010).
  - `ρ_factor::Float64=0.54`: The factor ``f_\rho`` above. The default is the value used by Sun et al. (2020a, Eq. 13).

# Returns

  - The dynamical equilibrium pressure, in erg cm^-3. Divide it by the Boltzmann constant (`Unitful.k`) to get ``P_\mathrm{DE} / k_\mathrm{B}``, e.g., in K cm^-3.

# References

P. C. van der Kruit (1988). *The three-dimensional distribution of light and mass in disks of spiral galaxies*. Astronomy and Astrophysics, **192**, 117. [1988A&A...192..117V](https://scixplorer.org/abs/1988A&A...192..117V)

M. Kregel et al. (2002). *Flattening and truncation of stellar discs in edge-on spiral galaxies*. Monthly Notices of the Royal Astronomical Society, **334(3)**, 646. [doi:10.1046/j.1365-8711.2002.05556.x](https://doi.org/10.1046/j.1365-8711.2002.05556.x)

E. C. Ostriker et al. (2010). *REGULATION OF STAR FORMATION RATES IN MULTIPHASE GALACTIC DISKS: A THERMAL/DYNAMICAL EQUILIBRIUM MODEL*. The Astrophysical Journal, **721(2)**, 975. [doi:10.1088/0004-637X/721/2/975](https://doi.org/10.1088/0004-637X/721/2/975)

J. Sun et al. (2020). *Dynamical Equilibrium in the Molecular ISM in 28 Nearby Star-forming Galaxies*. The Astrophysical Journal, **892(2)**, 148. [doi:10.3847/1538-4357/ab781c](https://doi.org/10.3847/1538-4357/ab781c)

J. Sun et al. (2023). *Star Formation Laws and Efficiencies across 80 Nearby Galaxies*. The Astrophysical Journal Letters, **945(2)**, L19. [doi:10.3847/2041-8213/acbd9c](https://doi.org/10.3847/2041-8213/acbd9c)
"""
function dynamicalEquilibriumPressure(
    Σ_gas::Number,
    Σ_star::Number,
    R_star::Unitful.Length;
    σ_z::Unitful.Velocity=11.0u"km/s",
    ρ_factor::Float64=0.54,
)::Number

    # Stellar density at the midplane
    ρ_star = Σ_star / (ρ_factor * R_star)

    P_DE = (π * u"G" / 2) * Σ_gas^2 + Σ_gas * sqrt(2 * u"G" * ρ_star) * σ_z

    return uconvert(u"erg * cm^-3", P_DE)

end

@doc raw"""
    feedbackYield(
        r::AbstractVector{<:Unitful.Length},
        Σ_atomic::AbstractVector{<:Number},
        Σ_molecular::AbstractVector{<:Number},
        Σ_star::AbstractVector{<:Number},
        Σ_sfr::AbstractVector{<:Number},
        R_star::Unitful.Length;
        <keyword arguments>
    )::Vector{<:Unitful.Velocity}

Compute the feedback yield, ``\Upsilon_\mathrm{fb} = P_\mathrm{DE} / \Sigma_\mathrm{SFR}``, for each bin of a radial profile.

The feedback yield is the ISM pressure resulting from the injection of momentum and energy by stellar feedback, per unit stellar mass formed (Ostriker et al. 2022; Sun et al. 2023, Sect. 3.4). The surface densities are first smoothed over `smooth_width` (see [`smoothProfile`](@ref)), and then ``P_\mathrm{DE}`` is computed from the smoothed values (see [`dynamicalEquilibriumPressure`](@ref)), as the observers do for their apertures. ``P_\mathrm{DE}`` grows as ``\Sigma_\mathrm{gas}^2``, so the averaging scale matters: the default is the 1.5 kpc resolution of Sun et al. (2023).

# Arguments

  - `r::AbstractVector{<:Unitful.Length}`: Bin centers of the profiles (radial distances). The bins must have the same width.
  - `Σ_atomic::AbstractVector{<:Number}`: Surface density of the atomic gas (including helium). Empty bins (NaN) are taken as 0.
  - `Σ_molecular::AbstractVector{<:Number}`: Surface density of the molecular gas (including helium). Empty bins (NaN) are taken as 0.
  - `Σ_star::AbstractVector{<:Number}`: Stellar surface density. Empty bins (NaN) are taken as 0.
  - `Σ_sfr::AbstractVector{<:Number}`: Surface density of the star formation rate. Empty bins (NaN) are taken as 0.
  - `R_star::Unitful.Length`: Scale length of the stellar disc (see [`stellarScaleLength`](@ref)).
  - `smooth_width::Unitful.Length=PXSIZE_SUN2023`: Full width of the running window used to smooth the surface densities. Use 0 to skip the smoothing.
  - `σ_z::Unitful.Velocity=SIGMA_GAS_Z_SUN2023`: Vertical velocity dispersion of the gas. See [`dynamicalEquilibriumPressure`](@ref).
  - `ρ_factor::Float64=RHO_STAR_FACTOR_SUN2020`: Factor ``f_\rho`` in ``\rho_\star = \Sigma_\star / (f_\rho \, R_\star)``, for the stellar density at the midplane. See [`dynamicalEquilibriumPressure`](@ref).

# Returns

  - The feedback yield for each bin, in km s^-1. It is NaN where it is not finite (e.g., where there is no star formation within the window).

# References

E. C. Ostriker and C.-G. Kim (2022). *Pressure-regulated, Feedback-modulated Star Formation in Disk Galaxies*. The Astrophysical Journal, **936(2)**, 137. [doi:10.3847/1538-4357/ac7de2](https://doi.org/10.3847/1538-4357/ac7de2)

J. Sun et al. (2023). *Star Formation Laws and Efficiencies across 80 Nearby Galaxies*. The Astrophysical Journal Letters, **945(2)**, L19. [doi:10.3847/2041-8213/acbd9c](https://doi.org/10.3847/2041-8213/acbd9c)
"""
function feedbackYield(
    r::AbstractVector{<:Unitful.Length},
    Σ_atomic::AbstractVector{<:Number},
    Σ_molecular::AbstractVector{<:Number},
    Σ_star::AbstractVector{<:Number},
    Σ_sfr::AbstractVector{<:Number},
    R_star::Unitful.Length;
    smooth_width::Unitful.Length=PXSIZE_SUN2023,
    σ_z::Unitful.Velocity=SIGMA_GAS_Z_SUN2023,
    ρ_factor::Float64=RHO_STAR_FACTOR_SUN2020,
)::Vector{<:Unitful.Velocity}

    (
        length(Σ_atomic) == length(Σ_molecular) == length(Σ_star) == length(Σ_sfr) == length(r) ||
        throw(ArgumentError("feedbackYield: `r` and every surface density must have the same \
        length"))
    )

    # Smooth the surface densities to the resolution of the observations
    Σ_gas    = smoothProfile(r, Σ_atomic, smooth_width) .+ smoothProfile(r, Σ_molecular, smooth_width)
    Σ_star_s = smoothProfile(r, Σ_star, smooth_width)
    Σ_sfr_s  = smoothProfile(r, Σ_sfr, smooth_width)

    P_DE = dynamicalEquilibriumPressure.(Σ_gas, Σ_star_s, R_star; σ_z, ρ_factor)

    Υ_fb = uconvert.(u"km/s", P_DE ./ Σ_sfr_s)

    return map(x -> isfinite(x) ? x : NaN * u"km/s", Υ_fb)

end
