import ee

MAX_CLOUD_PROBABILITY = 30

def mask_clouds(img):
    clouds = ee.Image(img.get('cloud_mask')).select('probability')
    is_not_cloud = clouds.lt(MAX_CLOUD_PROBABILITY)
    return img.updateMask(is_not_cloud)

def mask_qa(image):
    scl = image.select('SCL')
    mask = scl.neq(11).And(scl.neq(2)).And(scl.neq(1)).And(scl.neq(0))
    return image.updateMask(mask)

def mask_water(img):
    return img.updateMask(img.select('SCL').neq(6))

def mask_edges(img):
    return img.updateMask(
        img.select('B8A').mask().updateMask(img.select('B9').mask())
    )

def band_rename(img):
    return img.select(
        ['B2', 'B3', 'B4', 'B5', 'B6', 'B7', 'B8', 'B8A', 'B11', 'B12', 'TCI_R', 'TCI_G', 'TCI_B'],
        ['BLUE', 'GREEN', 'RED', 'RE_1', 'RE_2', 'RE_3', 'NIR', 'RE_4', 'SWIR_1', 'SWIR_2', 'TCI_R', 'TCI_G', 'TCI_B']
    )

def ndvi_calc(img):
    return img.normalizedDifference(['NIR', 'RED']).rename('NDVI')

def evi_calc(img):
    num = img.select('NIR').subtract(img.select('RED')).multiply(2.5)
    den = img.select('NIR').add(img.select('RED').multiply(6)).subtract(img.select('BLUE').multiply(7.5)).add(1.0)
    return num.divide(den).rename('EVI')

def savi_calc(img):
    num = img.select('NIR').subtract(img.select('RED'))
    den = img.select('NIR').add(img.select('RED')).add(0.5).multiply(1.5)
    return num.divide(den).rename('SAVI')

def svvi_calc(img):
    vis_std = img.select(['BLUE', 'GREEN', 'RED', 'NIR', 'SWIR_1', 'SWIR_2']).reduce(ee.Reducer.stdDev())
    nir_swir_std = img.select(['NIR', 'SWIR_1', 'SWIR_2']).reduce(ee.Reducer.stdDev())
    return vis_std.subtract(nir_swir_std).rename('SVVI')

def ndwi_calc(img):
    return img.normalizedDifference(['SWIR_1', 'RE_4']).rename('NDWI')

def nbr_calc(img):
    return img.normalizedDifference(['SWIR_2', 'RE_4']).rename('NBR')

def neighbor_sd_calc(img):
    kernel = ee.Kernel.square(1)
    return img.select('NDVI').reduceNeighborhood(ee.Reducer.stdDev(), kernel).rename('NDVI_sd')

def add_indices(img):
    temp = img.toFloat().divide(10000)
    with_indices = img.addBands(ndvi_calc(img).multiply(10000).toInt16()) \
                      .addBands(evi_calc(temp).multiply(10000).toInt16()) \
                      .addBands(savi_calc(temp).multiply(10000).toInt16()) \
                      .addBands(svvi_calc(temp).multiply(10000).toInt16()) \
                      .addBands(ndwi_calc(temp).multiply(10000).toInt16()) \
                      .addBands(nbr_calc(temp).multiply(10000).toInt16())
    with_indices = with_indices.addBands(neighbor_sd_calc(with_indices).multiply(10).toInt16())
    return with_indices

def get_s2_collection(start_date, end_date, region, add_indices_bool):
    s2_sr = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    s2_clouds = ee.ImageCollection('COPERNICUS/S2_CLOUD_PROBABILITY')

    s2_sr.filterBounds(region)

    s2_sr = s2_sr.filterDate(start_date, end_date).filterBounds(region)
    s2_clouds = s2_clouds.filterDate(start_date, end_date).filterBounds(region)

    join = ee.Join.saveFirst('cloud_mask')
    joined = join.apply(s2_sr, s2_clouds,
                        ee.Filter.equals(leftField='system:index', rightField='system:index'))

    s2_cm = ee.ImageCollection(joined).map(mask_clouds).map(mask_water).map(band_rename)
    if add_indices_bool:
        s2_cm = s2_cm.map(add_indices)
    return s2_cm

def get_dnbr(start_pre,end_pre,start_post,end_post,region):
    image_pre = get_s2_collection(start_pre, end_pre, region, False).median()
    image_post = get_s2_collection(start_post, end_post, region, False).median()

    nbr_pre = image_pre.normalizedDifference(['SWIR_2', 'RE_4'])
    nbr_post = image_post.normalizedDifference(['SWIR_2', 'RE_4'])
    return nbr_post.subtract(nbr_pre).multiply(10000).toInt16()

def get_s2pheno_im(year, region):
    # Create date range strings for the specified year
    start_date = ee.Date(f"{year}-01-01")
    end_date = ee.Date(f"{year}-12-31")

    # Load VIIRS phenology collection
    pheno = ee.ImageCollection("NOAA/VIIRS/001/VNP22Q2")

    # Get modal DOY for max greenness and mid senescence phases
    maxdate = pheno.filterDate(start_date, end_date) \
                   .filterBounds(region) \
                   .select('Onset_Greenness_Maximum_1') \
                   .mode()

    mindate = pheno.filterDate(start_date, end_date) \
                   .filterBounds(region) \
                   .select('Date_Mid_Senescence_Phase_1') \
                   .mode()

    # Adjust raw DOY values using dataset's offset and mask invalid values
    offset = (int(year) - 2000) * 366
    maxdate = maxdate.subtract(offset).updateMask(maxdate.lt(32767))
    mindate = mindate.subtract(offset).updateMask(mindate.lt(32767))

    # Reduce to region-level values
    maxdate_doy = maxdate.reduceRegion(ee.Reducer.mode(), region, 500).values().get(0)
    mindate_doy = mindate.reduceRegion(ee.Reducer.mode(), region, 500).values().get(0)

    # Convert DOY to date and define 30-day windows
    maxgreen_start = start_date.advance(maxdate_doy, 'day')
    maxgreen_end = maxgreen_start.advance(30, 'day')
    postgreen_start = start_date.advance(mindate_doy, 'day')
    postgreen_end = postgreen_start.advance(30, 'day')

    # Collect Sentinel-2 composites
    maxgreen_imCol = get_s2_collection(maxgreen_start, maxgreen_end, region, True)
    maxgreen_im = maxgreen_imCol.median()

    postgreen_imCol = get_s2_collection(postgreen_start, postgreen_end, region, True)
    postgreen_im = postgreen_imCol.median()

    # Calculate NDVI difference and ratio
    ndvi_gmins = maxgreen_im.select('NDVI').subtract(postgreen_im.select('NDVI')).rename('NDVI_GminS')
    ndvi_gdivs = maxgreen_im.select('NDVI').divide(postgreen_im.select('NDVI')).rename('NDVI_GdivS')

    # Append suffixes and merge bands
    bandnames = postgreen_im.bandNames()
    new_bandnames_g = bandnames.map(lambda b: ee.String(b).cat('_G'))
    new_bandnames_s = bandnames.map(lambda b: ee.String(b).cat('_S'))

    # Rename and combine
    maxgreen_im = maxgreen_im.rename(new_bandnames_g)
    postgreen_im = postgreen_im.rename(new_bandnames_s)

    proj = maxgreen_imCol.first().select('SWIR_1').projection()

    combined_im = maxgreen_im.addBands(postgreen_im) \
                             .addBands(ndvi_gmins) \
                             .addBands(ndvi_gdivs) \
                             .reproject(crs=proj)

    print('Max green image start:', maxgreen_start.getInfo())
    print('Senescence image start:', postgreen_start.getInfo())

    return combined_im
