"""
Spherical harmonics evaluation for SOAP.

Uses LegendrePolynomials.jl for associated Legendre polynomials.
"""

using LegendrePolynomials

"""
    real_spherical_harmonic(l::Int, m::Int, θ::Float64, φ::Float64)

Compute real (tesseral) spherical harmonic Y_l^m(θ, φ).

Convention (matching dscribe):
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

# Reference
Uses standard normalization: ∫ Y_lm Y_l'm'* dΩ = δ_ll' δ_mm'
"""
function real_spherical_harmonic(l::Int, m::Int, θ::Float64, φ::Float64)
    if abs(m) > l
        error("Invalid m=$m: must have |m| ≤ l=$l")
    end
    
    # Associated Legendre polynomial P_l^|m|(cos θ)
    x = cos(θ)
    abs_m = abs(m)
    
    # Compute standard (unnormalized) associated Legendre polynomial
    # LegendrePolynomials.Plm includes Condon-Shortley phase (-1)^m by default
    plm_value = Plm(x, l, abs_m; norm=Val(:standard))
    
    # Spherical harmonic normalization factor:
    # Y_lm = sqrt((2l+1)/(4π) * (l-|m|)!/(l+|m|)!) * P_l^|m|(cos θ) * e^(im φ)
    #
    # Use big integers to avoid overflow for large factorials
    factorial_ratio = factorial(big(l - abs_m)) / factorial(big(l + abs_m))
    norm_factor = sqrt((2l + 1) * factorial_ratio / (4π))
    
    # Complex spherical harmonic
    ylm_complex = norm_factor * plm_value * exp(1im * m * φ)
    
    # Convert to real spherical harmonics (tesseral harmonics)
    if m < 0
        # Y_l^(-|m|) = √2 * Im(Y_l^|m|)
        return sqrt(2) * imag(ylm_complex)
    elseif m == 0
        # Y_l^0 is already real
        return real(ylm_complex)
    else  # m > 0
        # Y_l^m = √2 * Re(Y_l^m)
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
