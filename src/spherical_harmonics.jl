"""
Spherical harmonics evaluation for SOAP.

Wraps existing Julia packages and provides real spherical harmonics.
"""

# Will use LegendrePolynomials.jl or WignerSymbols.jl
# For now, provide interface

"""
    real_spherical_harmonic(l::Int, m::Int, θ::Float64, φ::Float64)

Compute real (tesseral) spherical harmonic Y_l^m(θ, φ).

Convention:
- m < 0: √2 * Im(Y_l^|m|)
- m = 0: Y_l^0
- m > 0: √2 * Re(Y_l^m)

# Arguments
- `l`: Angular momentum (degree)
- `m`: Order (-l ≤ m ≤ l)
- `θ`: Polar angle [0, π]
- `φ`: Azimuthal angle [0, 2π]

# Returns
- Real spherical harmonic value
"""
function real_spherical_harmonic(l::Int, m::Int, θ::Float64, φ::Float64)
    # Placeholder - will integrate LegendrePolynomials.jl
    # For now, simple implementation
    
    if abs(m) > l
        error("Invalid m: must have |m| ≤ l")
    end
    
    # Compute associated Legendre polynomial P_l^|m|(cos θ)
    # and apply normalization + phase
    
    # Normalization constant
    norm = sqrt((2l + 1) / 4π * factorial(l - abs(m)) / factorial(l + abs(m)))
    
    # Placeholder: Need proper associated Legendre implementation
    # This is where we'll use LegendrePolynomials.jl
    plm_value = 1.0  # TODO: Implement with LegendrePolynomials.Plm
    
    ylm_complex = norm * plm_value * exp(1im * m * φ)
    
    # Convert to real spherical harmonics
    if m < 0
        return sqrt(2) * imag(ylm_complex)
    elseif m == 0
        return real(ylm_complex)
    else  # m > 0
        return sqrt(2) * real(ylm_complex)
    end
end

"""
    cartesian_to_spherical(x::Float64, y::Float64, z::Float64)

Convert Cartesian coordinates to spherical (r, θ, φ).

# Returns
- `(r, θ, φ)`: radial distance, polar angle, azimuthal angle
"""
function cartesian_to_spherical(x::Float64, y::Float64, z::Float64)
    r = sqrt(x^2 + y^2 + z^2)
    
    if r < 1e-10
        return (0.0, 0.0, 0.0)
    end
    
    θ = acos(clamp(z / r, -1.0, 1.0))
    φ = atan(y, x)
    
    # Ensure φ ∈ [0, 2π]
    if φ < 0
        φ += 2π
    end
    
    return (r, θ, φ)
end

"""
    spherical_to_cartesian(r::Float64, θ::Float64, φ::Float64)

Convert spherical coordinates to Cartesian (x, y, z).
"""
function spherical_to_cartesian(r::Float64, θ::Float64, φ::Float64)
    x = r * sin(θ) * cos(φ)
    y = r * sin(θ) * sin(φ)
    z = r * cos(θ)
    
    return (x, y, z)
end
