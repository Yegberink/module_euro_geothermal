"""Resample the same area-potential input independently onto each branch's grid."""


rule resample_power_eligibility:
    input:
        nc="<resources>/automatic/temperature_voxel.nc",
        power=["<resources>/automatic/{shapes}/generic/clipped_temp_voxel.nc"],
        heat=[],
        area_potential="<area_potential>",
    output:
        fraction="<resources>/automatic/{shapes}/{scenario}/eligibility/power_fraction.tif",
    log:
        "<logs>/{shapes}/{scenario}/resample_power_eligibility.log",
    conda:
        "../envs/module.yaml"
    script:
        "../scripts/resample_eligibility.py"


rule resample_heat_eligibility:
    input:
        nc="<resources>/automatic/temperature_voxel.nc",
        power=[],
        heat=["<resources>/automatic/{shapes}/{scenario}/heat_extent.json"],
        area_potential="<area_potential>",
    output:
        fraction="<resources>/automatic/{shapes}/{scenario}/eligibility/heat_fraction.tif",
    log:
        "<logs>/{shapes}/{scenario}/resample_heat_eligibility.log",
    conda:
        "../envs/module.yaml"
    script:
        "../scripts/resample_eligibility.py"
