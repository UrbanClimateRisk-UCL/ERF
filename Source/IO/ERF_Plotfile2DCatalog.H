#ifndef ERF_PLOTFILE2DCATALOG_H_
#define ERF_PLOTFILE2DCATALOG_H_

#include <optional>
#include <string>

#include <AMReX_Vector.H>

enum class LandSurfaceType : int;

namespace plotfile2d
{

enum class DiagnosticID
{
    ZSurf,
    LandMask,
    UrbFrac,
    MapFac,
    LatM,
    LonM,
    UStar,
    WStar,
    TStar,
    QStar,
    Olen,
    Pblh,
    TSurf,
    QSurf,
    Z0,
    OLR,
    SensFlux,
    LatenFlux,
    SurfPres,
    SeaLevelPressure,
    PrecipTotalAccum,
    PrecipRainAccum,
    PrecipSnowAccum,
    PrecipGraupelAccum,
    PrecipHailAccum,
    PrecipFrozenAccum,
    IntegratedQv,
    IntegratedQc,
    IntegratedQi,
    IntegratedQr,
    IntegratedQs,
    IntegratedQg,
    SurfaceDiagnosticSource,
    SensibleHeatFlux,
    LatentHeatFlux,
    ShocUStar,
    ShocOlen,
    ShocWthvSfc,
    LandSurfaceTsfC,
    LandSurfaceEmissivity,
    LandSurfaceAlbDirVis,
    LandSurfaceAlbDirNir,
    LandSurfaceAlbDifVis,
    LandSurfaceAlbDifNir,
    LandSurfaceCosZenith,
    LandSurfaceSwFluxDn,
    LandSurfaceSwFluxDnDirVis,
    LandSurfaceSwFluxDnDirNir,
    LandSurfaceSwFluxDnDifVis,
    LandSurfaceSwFluxDnDifNir,
    LandSurfaceLwFluxDn,
    LandSurfaceGrdflx,
    LandSurfaceFira,
    LandSurfaceSav,
    LandSurfaceSag,
    LandSurfaceAlbedo,
    LandSurfaceSfcrunoff,
    LandSurfaceUdrunoff,
    NoahmpTemperature2mVegetated,
    NoahmpTemperature2mBare,
    NoahmpWaterVaporMixingRatio2mVegetated,
    NoahmpWaterVaporMixingRatio2mBare,
    NoahmpVegetationFraction,
    NoahmpUrbanTreeTemperature,
    NoahmpUrbanVegetatedGroundTemperature,
    NoahmpUrbanTreeEvapotranspiration,
    NoahmpUrbanVegetatedGroundEvapotranspiration,
    Temperature2m,
    WaterVaporMixingRatio2m,
    NearSurfaceDiagnosticSource,
    SuewsExchangeTime,
    SuewsGridId,
    SuewsHeight,
    SuewsFeedback,
    SuewsWindSpeed,
    SuewsRelativeHumidity,
    SuewsAirTemperature,
    SuewsPressure,
    SuewsRain,
    SuewsQh,
    SuewsQe,
    SuewsEvaporation,
    SuewsUStar,
    SuewsSurfaceTemperature,
    SuewsHeatAdded,
    SuewsWaterAdded,
    SuewsRhoTheta,
    SuewsRhoQv,
    SuewsCumulative,
    SuewsQn,
    SuewsQf,
    SuewsQs,
    SuewsRunoff,
    SuewsSwUp,
    SuewsLwUp,
    SuewsQhApplied,
    SuewsZ0m,
    SuewsZdm,
    DynamicSoilBase
};

enum class DiagnosticCategory
{
    Geometry,
    SurfaceLayer,
    Radiation,
    SurfaceFlux,
    PBL,
    SurfaceState,
    Precipitation,
    ColumnIntegral,
    LandSurface,
    SampledLevel
};

enum class MissingPolicy
{
    AlwaysAvailable,
    FillZeroWhenUnavailable,
    FillMinus999WhenUnavailable
};

struct DiagnosticDescriptor
{
    DiagnosticID id;
    const char* name;
    const char* long_name;
    const char* units;
    DiagnosticCategory category;
    MissingPolicy missing_policy;
    // Shared fields are selected by provider inventory alone. A private
    // field additionally requires the named scheme, even for a fallback list.
    std::optional<LandSurfaceType> required_lsm = std::nullopt;
};

const amrex::Vector<DiagnosticDescriptor>& diagnostic_catalog ();

amrex::Vector<std::string> diagnostic_names ();

const DiagnosticDescriptor* find_diagnostic (const std::string& name);

// Runtime Noah-MP soil descriptors use the provider's actual configured layer
// count. Their IDs are unique within the returned runtime inventory.
amrex::Vector<std::string> dynamic_soil_diagnostic_names (int nsoil);
amrex::Vector<std::string>
dynamic_soil_diagnostic_names (const amrex::Vector<std::string>& active_lsm_names);
const DiagnosticDescriptor* find_dynamic_soil_diagnostic (const std::string& name);
bool is_dynamic_soil_diagnostic_name (const std::string& name);

} // namespace plotfile2d

#endif
