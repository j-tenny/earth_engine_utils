import ee
def get_mtbs_yr(start_date='1980-01-01', end_date='2100-12-31', geometry=None):
    "Get most recent MTBS burn year with band for each severity class (YR_UL, YR_LOW, YR_MOD, YR_HI, YR_IG)"

    # Load the MTBS annual burn severity mosaics
    mtbs_col = ee.ImageCollection("USFS/GTAC/MTBS/annual_burn_severity_mosaics/v1")
    mtbs_col = mtbs_col.filterDate(start_date, end_date)
    if geometry is not None:
        mtbs_col = mtbs_col.filterBounds(geometry)

    # Create band for each severity class that stores year of burn (masked to severity) or zero
    def get_im_yr(im):
        im = im.rename('Burn_Severity')
        year = ee.Date(im.get('system:time_start')).get('year')

        im_yr_1 = im.eq(1).multiply(year).rename('YR_UL').toUint16()
        im_yr_2 = im.eq(2).multiply(year).rename('YR_LOW').toUint16()
        im_yr_3 = im.eq(3).multiply(year).rename('YR_MOD').toUint16()
        im_yr_4 = im.eq(4).multiply(year).rename('YR_HI').toUint16()
        im_yr_5 = im.eq(5).multiply(year).rename('YR_IG').toUint16()

        im_yr = (
            im_yr_1
            .addBands(im_yr_2)
            .addBands(im_yr_3)
            .addBands(im_yr_4)
            .addBands(im_yr_5)
        )
        return im_yr

    # Get most recent burn year (with band for each severity class)
    mtbs_yr_col = mtbs_col.map(get_im_yr)
    mtbs_yr_max = mtbs_yr_col.max()
    return mtbs_yr_max