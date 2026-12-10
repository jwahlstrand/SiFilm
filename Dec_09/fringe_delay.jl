# Probe-reference delay from the fringe spacing of the mean interferogram of one binned raster file:
# the spectrum is resampled onto a uniform frequency grid and the |FFT| peak away from DC gives τ.
# Usage: julia fringe_delay.jl <file>_binned.h5
using HDF5, Statistics, FFTW
f = ARGS[1]
h = h5open(f); wl = read(h["wls"]); b = read(h["b2"]); close(h)
s = vec(mean(b, dims=2))
println("wl range ", extrema(wl), " nm")
c = 299.792458  # nm/fs
ω = 2π*c ./ wl            # rad/fs
N = 8192
ωg = range(minimum(ω), maximum(ω), length=N)
o = sortperm(ω); ωs = ω[o]; ss = s[o]
y = [begin k = clamp(searchsortedlast(ωs, x), 1, length(ωs)-1); t=(x-ωs[k])/(ωs[k+1]-ωs[k]); ss[k]*(1-t)+ss[k+1]*t end for x in ωg]
y .-= mean(y)
F = abs.(fft(y .* (0.5 .- 0.5cos.(2π*(0:N-1)/(N-1)))))
dω = step(ωg); t = (0:N-1) .* 2π/(N*dω)   # fs
m = 40:N÷2   # skip the DC lobe
k = m[argmax(F[m])]
# parabolic peak refinement
a,b0,cc = F[k-1],F[k],F[k+1]; d = 0.5(a-cc)/(a-2b0+cc)
τ = (k-1+d)*2π/(N*dω)
println("peak delay τ = ", round(τ, digits=1), " fs; fringe period at 925 nm = ",
        round(925^2/(c*τ), digits=3), " nm; max t in grid ", round(t[N÷2], digits=0), " fs")
# Nyquist-like limit from spectrometer sampling at the probe center
i = argmin(abs.(wl .- 925)); dλ = abs(wl[i+1]-wl[i])
println("pixel spacing at 925 nm = ", round(dλ, digits=4), " nm; delay with 2 px per fringe = ",
        round(925^2/(c*2dλ), digits=0), " fs")
