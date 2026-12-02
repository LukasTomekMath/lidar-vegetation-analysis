#pragma once
#include "MetricDefinitionsSentinel.h"
#include "RasterIO.h"                 

namespace VI {

#define VEG_INDICES(X) \
    X(BAI, (BLUE - NIR) / (BLUE + NIR))                     /* Built-up Area Index */ \
    X(CGI, NIR / (GREEN + RE1))                             /* Chlorophyll Green Index */ \
    X(GEMI, calculateGEMI(NIR, RED))                        /* Global Environmental Monitoring Index */ \
    X(GI, GREEN / RED)                                      /* Greenness Index */ \
    X(gNDVI, (NIR - GREEN) / (NIR + GREEN))                 /* Green Normalized Difference Vegetation Index */ \
    X(LCCI, RE3 / RE1)                                      /* Leaf Chlorophyll Content Index */ \
    X(MSI, SWIR1 / NIR)                                     /* Moisture Stress Index */ \
    X(NDRESWIR, (RE2 - SWIR2) / (RE2 + SWIR2))              /* Normalized Difference Red-Edge and SWIR2 */ \
    X(NDTI, (SWIR1 - SWIR2) / (SWIR1 + SWIR2))              /* Normalized Difference Tillage Index */ \
    X(NDVI, (NIR - RED) / (NIR + RED))                      /* Normalized Difference Vegetation Index */ \
    X(reNDVI, (NIR - RE1) / (NIR + RE1))                    /* Red-Edge Normalized Difference Vegetation Index */ \
    X(NDWI1, (NIR - SWIR1) / (NIR + SWIR1))                 /* Normalized Difference Water Index 1 */ \
    X(NDWI2, (NIR - SWIR2) / (NIR + SWIR2))                 /* Normalized Difference Water Index 2 */ \
    X(NHI, (SWIR1 - GREEN) / (SWIR1 + GREEN))               /* Normalized Humidity Index */ \
    X(REPA, RED + RE1 + RE2 + RE3 + NIR)                    /* Red-Edge Peak Area */ \
    X(DIRESWIR, RED - SWIR1)                                /* Red SWIR1 Difference */ \
    X(RETVI, 100.0 * (NIR - RE1) - 10.0 * (NIR - GREEN))    /* Red-Edge Triangular Vegetation Index */ \
    X(SAVI, 1.5 * (NIR - RED) / (NIR + RED + 0.5))          /* Soil Adjusted Vegetation Index */ \
    X(SRBRE1, BLUE / RE1)                                   /* Blue and RE1 ratio */ \
    X(SRBRE2, BLUE / RE2)                                   /* Blue and RE2 ratio */ \
    X(SRBRE3, BLUE / RE3)                                   /* Blue and RE3 ratio */ \
    X(SRNIRB, NIR / BLUE)                                   /* NIR and Blue ratio */ \
    X(SRNIRG, NIR / GREEN)                                  /* NIR and Green ratio */ \
    X(SRNIRR, NIR / RED)                                    /* NIR and Red ratio */ \
    X(SRNIRRE1, NIR / RE1)                                  /* NIR and RE1 ratio */ \
    X(SRNIRRE2, NIR / RE2)                                  /* NIR and RE2 ratio */ \
    X(SRNIRRE3, NIR / RE3)                                  /* NIR and RE3 ratio */ \
    X(STI, SWIR1 / SWIR2)                                   /* Soil Tillage Index */ \
    X(WBI, (BLUE - RED) / (BLUE + RED))                     /* Water Body Index */

enum Index : std::size_t {
#define X(n, e) n,
    VEG_INDICES(X)
#undef X
    Count };

inline constexpr std::array<const char*, Count> names = {
#define X(n, e) #n,
    VEG_INDICES(X)
#undef X
};

inline double calculateGEMI(double NIR, double RED)
{
    const double eta =
        (2.0 * (NIR * NIR - RED * RED)
        + 1.5 * NIR + 0.5 * RED)
        / (NIR + RED + 0.5);

    return eta - 0.25 * eta * eta
        - (RED - 0.125) / (1.0 - RED);
}

inline constexpr std::array<double (*)(const Pixel&), Count> funcs = {
#define X(n, e) [](const Pixel& p) -> double { \
    [[maybe_unused]] const double BLUE = p.B02, GREEN = p.B03, RED = p.B04, \
                                  NIR = p.B08, NIRN = p.B8A, \
                                  RE1 = p.B05, RE2 = p.B06, RE3 = p.B07, \
                                  SWIR1 = p.B11, SWIR2 = p.B12; \
    return e; },
    VEG_INDICES(X)
#undef X
};
}

inline double cleanValue(double v, double noData) {
    return (!std::isfinite(v) || v == noData) ? NAN : v;
}

inline Pixel makePixel(const RasterData& r10, const RasterData& r20, size_t i10, size_t i20)
{
    Pixel p;
#define X(name) p.name = cleanValue(r10.bands[sentinel::name##_10m][i10], r10.noDataValues[sentinel::name##_10m]);
    SENTINEL_BANDS_10M(X)
#undef X
#define X(name) p.name = cleanValue(r20.bands[sentinel::name##_20m][i20], r20.noDataValues[sentinel::name##_20m]);
    SENTINEL_BANDS_20M(X)
#undef X

    const double s = p.SCL;
    if (!std::isfinite(s) || (s != 4 && s != 5)) {
#define X(name) p.name = NAN;
        SENTINEL_BANDS_10M(X)
        SENTINEL_BANDS_20M(X)
#undef X
    }

    p.validateReflectance();

    return p;
}