"""Schemas and empty output helpers."""

import geopandas as gpd
import numpy as np
import pandas as pd
import pandera.pandas as pa
from pyproj import CRS

DEMAND_COLUMN = "heat_potential_mwh_per_year"


class EfficiencyCurveSchema(pa.DataFrameModel):
    """Temperature-dependent conversion efficiencies for one cycle."""

    temperature_celsius: float = pa.Field(unique=True)
    efficiency: float = pa.Field()

    class Config:
        strict = True
        coerce = True

    @pa.check("temperature_celsius", "efficiency")
    def finite_values(cls, values):
        return np.isfinite(values)

    @pa.check("efficiency")
    def valid_efficiency(cls, values):
        return (values >= 0) & (values <= 1)

    @pa.dataframe_check
    def enough_points(cls, df):
        return len(df) >= 2

    @pa.check("temperature_celsius")
    def increasing_temperatures(cls, values):
        return np.all(np.diff(values) > 0)


def load_efficiency_curve_csv(csv_path, cycle):
    """Read and validate a cycle curve before interpolation."""
    try:
        df = EfficiencyCurveSchema.validate(pd.read_csv(csv_path), lazy=True)
    except (OSError, ValueError, pa.errors.SchemaError, pa.errors.SchemaErrors) as exc:
        raise ValueError(
            f"Invalid efficiency curve for {cycle!r} in {csv_path}: {exc}"
        ) from exc
    return df.temperature_celsius.to_numpy(), df.efficiency.to_numpy()


def _valid_geometry(series):
    return series.notna() & ~series.is_empty & series.is_valid


class PolygonSchema(pa.DataFrameModel):
    """Shared geometry and CRS requirements for user-provided polygons."""

    geometry: gpd.array.GeometryDtype = pa.Field()

    class Config:
        strict = False
        coerce = True

    @pa.check("geometry")
    def valid_polygons(cls, geometry):
        return _valid_geometry(geometry) & geometry.geom_type.isin(
            ["Polygon", "MultiPolygon"]
        )

    @pa.dataframe_check
    def declared_crs(cls, df):
        return isinstance(df, gpd.GeoDataFrame) and df.crs is not None


class ShapeSchema(PolygonSchema):
    """Contract for selected land aggregation polygons."""

    shape_id: str = pa.Field(unique=True)
    shape_class: str = pa.Field()

    @pa.check("shape_class")
    def land_only(cls, values):
        return values == "land"

    @pa.dataframe_check
    def has_land_regions(cls, df):
        return not df.empty


def validate_land_shapes(df):
    """Select land rows explicitly, then validate them with the shape model."""
    if "shape_class" not in df:
        raise ValueError("Shapes must include a shape_class column.")
    return ShapeSchema.validate(df.loc[df["shape_class"] == "land"].copy())


class HeatNetworksSchema(PolygonSchema):
    """Network polygons with unique IDs and finite, nonnegative annual demand."""

    area_id: str = pa.Field(unique=True)
    heat_potential_mwh_per_year: float = pa.Field()

    @pa.check(DEMAND_COLUMN)
    def valid_demand(cls, demand):
        return np.isfinite(demand) & (demand >= 0)


def validate_projected_crs(value):
    """Require metre-based projected coordinates for distances and buffers."""
    crs = CRS.from_user_input(value)
    if (
        not crs.is_projected
        or not crs.axis_info
        or any(axis.unit_conversion_factor != 1 for axis in crs.axis_info[:2])
    ):
        raise ValueError("crs.projected must be a projected CRS with metre units.")
    return crs


def validate_source_grid(source):
    """Check downloaded temperature coordinates before cropping or resampling."""
    CRS.from_user_input(source.attrs["crs"])
    for name in ("x", "y"):
        values = source[name].values
        if values.ndim != 1 or values.size < 2 or not np.isfinite(values).all():
            raise ValueError(
                f"Temperature coordinate {name!r} needs two finite centres."
            )
        steps = np.diff(values)
        if steps[0] == 0 or not np.allclose(steps, steps[0]):
            raise ValueError(
                f"Temperature coordinate {name!r} must be regularly spaced."
            )


def validate_temperature(source):
    """Check the downloaded temperature cube used for depth interpolation."""
    validate_source_grid(source)
    if set(source.temperature.dims) != {"depth_m", "y", "x"}:
        raise ValueError("Temperature must have depth_m, y and x dimensions.")
    depths = source.depth_m.values
    if not depths.size or not np.isfinite(depths).all() or np.any(np.diff(depths) <= 0):
        raise ValueError("Temperature depths must be finite and strictly increasing.")


def validate_gst1(records):
    """Interpret downloaded latitude/longitude/thickness rows as a regular grid."""
    if records.ndim != 2 or records.shape[1] != 3 or not records.shape[0]:
        raise ValueError("GST-1 XYZ data must contain exactly three columns")
    if not np.isfinite(records).all() or (records[:, 2] < 0).any():
        raise ValueError("GST-1 records must be finite with nonnegative thickness")

    latitudes = np.unique(records[:, 0])
    longitudes = np.unique(records[:, 1])
    shape = (latitudes.size, longitudes.size)
    if records.shape[0] != latitudes.size * longitudes.size:
        raise ValueError("GST-1 rows do not form a complete rectangular grid")
    grid = records.reshape(*shape, 3)
    if not (
        np.all(grid[:, :, 0] == latitudes[:, None])
        and np.all(grid[:, :, 1] == longitudes[None, :])
    ):
        raise ValueError("GST-1 rows must be ordered by latitude then longitude")
    for coordinates in (latitudes, longitudes):
        steps = np.diff(coordinates)
        if not steps.size or not np.allclose(steps, steps[0]):
            raise ValueError(
                "GST-1 axes must have at least two regularly spaced centres"
            )
    return latitudes, longitudes, grid[:, :, 2]


def validate_area_potential(source):
    """Check supplied raster metadata required for pixel-area calculations."""
    transform = source.transform
    if (
        source.count != 1
        or source.crs != CRS.from_epsg(4326)
        or transform.b != 0
        or transform.d != 0
        or transform.a <= 0
        or transform.e >= 0
        or not np.isclose(transform.a, -transform.e)
    ):
        raise ValueError(
            "Area potential must be a single-band, square, north-up WGS84 raster "
            "containing available square metres per pixel."
        )


def validate_fractions(values):
    """Reject invalid supplied areas after normalization, allowing float32 roundoff."""
    if not np.isfinite(values).all() or ((values < 0) | (values > 1 + 1e-5)).any():
        raise ValueError("Area fractions must be finite and within [0,1].")


class GeothermalRegionsSchema(pa.DataFrameModel):
    """Ordered regional results shared by power, heat, and combined outputs."""

    shape_id: str = pa.Field()
    category: str = pa.Field()
    carrier: str = pa.Field()
    technology: str = pa.Field()
    price_bin: str = pa.Field()
    bin_left: float = pa.Field(nullable=True)
    bin_right: float = pa.Field(nullable=True)
    potential: float = pa.Field(nullable=True)
    potential_unit: str = pa.Field()
    mean_specific_capex_power: float = pa.Field(nullable=True)
    mean_specific_capex_heat: float = pa.Field(nullable=True)
    mean_network_distance_m: float = pa.Field(nullable=True)
    n_cells: int = pa.Field()
    geometry: gpd.array.GeometryDtype = pa.Field()

    class Config:
        strict = True
        ordered = True
        coerce = True

    @pa.check("category")
    def valid_category(cls, values):
        return values.isin(["power", "heat", "contested"])

    @pa.check("carrier")
    def valid_carrier(cls, values):
        return values.isin(["power", "heat"])

    @pa.check("potential_unit")
    def valid_potential_unit(cls, values):
        return values.isin(["MW_e", "MWh_th/year"])

    @pa.check("mean_network_distance_m")
    def nonnegative_distance(cls, values):
        return values >= 0

    @pa.check("geometry")
    def valid_geometry(cls, values):
        return _valid_geometry(values)


def empty_geothermal_regions(crs=None) -> gpd.GeoDataFrame:
    df = pd.DataFrame(
        {
            name: pd.Series(dtype=str(column.dtype))
            for name, column in GeothermalRegionsSchema.to_schema().columns.items()
            if name != "geometry"
        }
    )
    return gpd.GeoDataFrame(df, geometry=gpd.GeoSeries([], crs=crs), crs=crs)
