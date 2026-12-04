using RadioTelescopeFEngine

filename = "/scratch/eschnett/voltage_hirax128.h5"

T = Float64

# HIRAX samples at 800 MS/s in the second Nyquist zone, as CHIME does. We simulate the sky
# frequencies at twice that rate and let `fengine` conjugate the channels (`nyquist_zone = 2`).
adc_frequency = 1.6e+9     # [Hz]
pfb_nsamples = 4096

# A Cyg A-like source. `cyga_snr` is its power relative to the receiver noise, per dish and
# channel at the beam centre, i.e. S / SEFD:
# 6 m dish, T_sys ≈ 50 K, aperture efficiency ≈ 0.6 → SEFD ≈ 8 kJy.
# Cyg A: ≈ 2.9 kJy at 600 MHz.
cyga_snr = 0.4

# Noise gets de-amplified by the FFT, so we choose a higher amplitude.
# Reduce it so that noise plus Cyg A load the quantizer as noise alone would.
noise = Noise{T}(sqrt(pfb_nsamples / (1 + cyga_snr)))

# MonochromaticSource(f, A, angle_x, angle_y)
Δf = adc_frequency / pfb_nsamples
sources = AbstractSource{T}[
    MonochromaticSource{T}(1025 * Δf, (1.0, 0.0), 0.0, 0.0),
    MonochromaticSource{T}(1441 * Δf, (1.0, 0.0), 0.0, 0.0),
    MonochromaticSource{T}(1905 * Δf, (1.0, 0.0), 0.0, 0.0),
    # Cyg A-like: broadband, unpolarized, slightly off zenith
    NoiseSource{T}(sqrt(cyga_snr) .* (noise_rms(noise), noise_rms(noise)), 0.02, 0.03),
]

frb_sources = FRBSource{T}[]

dishgrid = DishGrid{T}(6.3, 8.5)
dishes = Dish[]
for y in 0:15, x in 0:7
    push!(dishes, Dish(x, y))
end

# All HIRAX channels. HIRAX's frequency ids count down, f = (2048 - id) * 390625 Hz, while here
# f = channel * Δf.
freq_ids_HIRAX = collect(0:1023)
frequency_channels = 2048 .- freq_ids_HIRAX # 800 MHz ... 400.4 MHz

adc = ADC{T}(0, inv(adc_frequency))
pfb = PFB(4, pfb_nsamples, frequency_channels)

buffersize = 16384
ntimes = 25 * buffersize        # approx 1 sec

fengine(filename, noise, sources, frb_sources, dishgrid, dishes, adc, pfb, ntimes, buffersize; freq_ids=freq_ids_HIRAX, nyquist_zone=2)

# time h5repack --layout='voltage:CHUNK=4096x1x2x1024' --filter='voltage:GZIP=9' voltage_hirax.h5 voltage_hirax_compressed.h5
