// AquaCorr-Global: Landsat and Sentinel-2 land surface reflectance at the GLORIA field samples (same day).
// Paste into the Earth Engine Code Editor (https://code.earthengine.google.com), set the two names below and press Run.
// Then start both tasks in the Tasks tab. The two CSV files are the input of validate_gloria.py.

var POINTS = 'projects/YOUR_PROJECT/assets/gloria_points';   // table with day (YYYYMMDD), lat, lon: python validation/validate_gloria.py points
var DRIVE_FOLDER = 'aquacorr';

var BANDS = ['blue', 'green', 'red', 'nir', 'swir1'];
var MEDIANS = BANDS.map(function(b) { return b + '_med'; });
var kernel = ee.Kernel.square(1, 'pixels');

var points = ee.FeatureCollection(POINTS).map(function(f) {
  var lon = f.getNumber('lon'), lat = f.getNumber('lat'), day = f.getNumber('day').toInt().format('%d');
  // East of 100 degrees the morning image can have the UTC date of the day before.
  var from = ee.Number(ee.Algorithms.If(lon.gt(100), -12, 0));
  return ee.Feature(ee.Geometry.Point([lon, lat]), {day: day, lat: lat, lon: lon, from: from});
});

// Pixel at the point and median of 3 x 3 pixels; clear: no cloud and no shadow; water: classified as water.
var sample = function(point, image, reflectance, clear, water, cloudName, gridBand) {
  var all = reflectance
    .addBands(reflectance.reduceNeighborhood({reducer: ee.Reducer.median(), kernel: kernel}).rename(MEDIANS))
    .addBands(clear.rename('clear').toInt())
    .addBands(water.rename('water').toInt());
  var values = all.reduceRegion({reducer: ee.Reducer.first(), geometry: point.geometry(), crs: image.select(gridBand).projection()});
  return ee.Feature(null, values).copyProperties(point, ['day', 'lat', 'lon'])
    .set({image_id: image.get('system:index'), time: image.date().format('yyyy-MM-dd HH:mm:ss'), cloud_cover: image.get(cloudName)});
};

var atPoints = function(collection, one) {
  return points.map(function(point) {
    var day = ee.Date.parse('yyyyMMdd', point.getString('day'));
    var images = ee.ImageCollection(collection).filterBounds(point.geometry()).filterDate(day.advance(point.getNumber('from'), 'hour'), day.advance(1, 'day'));
    return ee.FeatureCollection(images.map(function(image) { return one(point, ee.Image(image)); }));
  }).flatten();
};

var landsat = function(collection, inBands) {
  return atPoints(collection, function(point, image) {
    var qa = image.select('QA_PIXEL');
    return sample(point, image, image.select(inBands, BANDS).multiply(0.0000275).add(-0.2),
      qa.bitwiseAnd(31).eq(0), qa.bitwiseAnd(128).neq(0), 'CLOUD_COVER', 'QA_PIXEL');
  });
};

var TM = ['SR_B1', 'SR_B2', 'SR_B3', 'SR_B4', 'SR_B5'];
var OLI = ['SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B6'];
var allLandsat = landsat('LANDSAT/LT05/C02/T1_L2', TM).merge(landsat('LANDSAT/LE07/C02/T1_L2', TM))
  .merge(landsat('LANDSAT/LC08/C02/T1_L2', OLI)).merge(landsat('LANDSAT/LC09/C02/T1_L2', OLI));

var sentinel2 = atPoints('COPERNICUS/S2_SR_HARMONIZED', function(point, image) {
  var scl = image.select('SCL');
  return sample(point, image, image.select(['B2', 'B3', 'B4', 'B8A', 'B11'], BANDS).divide(10000),
    scl.gte(4).and(scl.lte(7)), scl.eq(6), 'CLOUDY_PIXEL_PERCENTAGE', 'B3');
});

var save = function(collection, name) {
  Export.table.toDrive({
    collection: collection.filter(ee.Filter.notNull(['green'])),
    description: name, folder: DRIVE_FOLDER, fileFormat: 'CSV',
    selectors: ['image_id', 'time', 'day', 'lat', 'lon', 'cloud_cover', 'clear', 'water'].concat(BANDS, MEDIANS)
  });
};
save(allLandsat, 'gloria_land_landsat');
save(sentinel2, 'gloria_land_sentinel2');
