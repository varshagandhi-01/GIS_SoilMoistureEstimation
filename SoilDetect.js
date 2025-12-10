var studyRegionCoords = [[69.55753553429447, 23.67074113078182],
           [69.55753553429447, 23.34836115778436],
           [70.02994764366947, 23.34836115778436],
           [70.02994764366947, 23.67074113078182]
  ];
  
var studyRegion=ee.Geometry.Polygon(studyRegionCoords);
Map.centerObject(studyRegion,11)
Map.addLayer(studyRegion, {}, 'Study Area')

// 2. Define the Time Range for Analysis
var startDate = ee.Date('2017');
var endDate = ee.Date('2024');

var timeDifference = endDate.difference(startDate, 'day');
print(timeDifference);

// 3. Load and Process Sentinel-1 SAR Data
var sentinel1Data = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterDate(startDate, endDate)
  .filterBounds(studyRegion)
  .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .select('VV')// Select VV polarization for analysis
  
  print("unique orbit passes", sentinel1Data.aggregate_array('orbitProperties_pass').distinct());
  // Checking orbit pass types (Ascending/Descending)

// 4. Separate Ascending and Descending Orbit Data
var ascendingData=sentinel1Data.filter(ee.Filter.eq('orbitProperties_pass', 'ASCENDING'));
var descendingData=sentinel1Data.filter(ee.Filter.eq('orbitProperties_pass', 'DESCENDING'));

// Separates 'Ascending & Descending SAR images' for independent analysis
// Ascending = Evening Pass, Descending = Morning Pass

// 5. Create 10-day Temporal Composites
var dateList = ee.List.sequence(0,timeDifference, 10).map(function(interval){
  return ee.Date.fromYMD(2017,1,1).advance(interval,'days');
});

//For Ascending
var compositeAscending=ee.ImageCollection(dateList.map(function(date){
  var startDate=ee.Date(date);
  var endDate=startDate.advance(10,'days');
  
  var compositeImage=ascendingData.filterDate(startDate,endDate).mean();
  
  var bandCount=compositeImage.bandNames().size();
  
  return compositeImage
  .set('system:time_start', startDate.millis())
  .set('system:time_end', endDate.millis())
  .set('band_count', bandCount);
})).filter(ee.Filter.eq('band_count',1));

print(compositeAscending, 'Ascending composite');

//For Descending
var compositeDescending=ee.ImageCollection(dateList.map(function(date){
  var startDate=ee.Date(date);
  var endDate=startDate.advance(10,'days');
  
  var compositeImage=descendingData.filterDate(startDate,endDate).mean();
  
  var bandCount=compositeImage.bandNames().size();
  
  return compositeImage
  .set('system:time_start', startDate.millis())
  .set('system:time_end', endDate.millis())
  .set('band_count', bandCount);
})).filter(ee.Filter.eq('band_count',1));

print(compositeDescending, 'Descending composite');

// 6. Convert SAR Data from dB to linear scale and Apply Speckle filter
var processSAR=function(image){
  var sigmaNaught=ee.Image(10).pow(image.divide(10)).rename('sigma');// Convert dB to power scale
  var speckleReduced=sigmaNaught.focalMean(30,'square','meters');// Apply speckle reduction
// Applies 30m focal mean filter to remove speckle noise. 

  return speckleReduced.copyProperties(image,image.propertyNames());
};

var sigmaAscending=compositeAscending.map(processSAR);
var sigmaDescending=compositeDescending.map(processSAR);

// 7. Load and Process Land Cover Masks
var waterMask=ee.ImageCollection("GOOGLE/DYNAMICWORLD/V1").select('label')
  .filterDate(startDate,endDate)
  .filterBounds(studyRegion)
  .mode()
  .eq(0)// Water class
  .not();// Invert mask to exclude water pixels
  
var urbanMask=ee.ImageCollection("GOOGLE/DYNAMICWORLD/V1").select('label')
  .filterDate(startDate,endDate)
  .filterBounds(studyRegion)
  .mode()
  .eq(6)// Urban class
  .not();// Invert mask to exclude urban pixels
  
// Loads land cover maps to mask out water and urban areas from soil moisture analysis.  
// Uses '.mode().eq(0).not()' for water exclusion, and '.mode().eq(6).not()' for urban exclusion.  

// 8 Normalize and Compute Soil Moisture Index
var minAscending=sigmaAscending.min();
var maxAscending=sigmaAscending.max();

var soilMoistureAscending=sigmaAscending.map(function(image){
  var moistureIndex=image.subtract(minAscending).divide(maxAscending.subtract(minAscending));
  // This scales the backscatter values between 0 (dry) and 1 (wet).
    
  var dateFormatted=image.date().format('YYYY-MM-DD');
  return moistureIndex.multiply(waterMask).multiply(urbanMask)
  .rename('SoilMoisture_ASC')
  .copyProperties(image,['system:time_start'])
  .set('date',ee.String(dateFormatted));
  
});

Map.addLayer(soilMoistureAscending.filterDate('2020','2024').toBands().clip(studyRegion),{},'Soil Moisture Ascending',false);

// 8 Normalize and Compute Soil Moisture Index
var minDescending=sigmaDescending.min();
var maxDescending=sigmaDescending.max();

var soilMoistureDescending=sigmaDescending.map(function(image){
  var moistureIndex=image.subtract(minDescending).divide(maxDescending.subtract(minDescending));
  // This scales the backscatter values between 0 (dry) and 1 (wet).
    
  var dateFormatted=image.date().format('YYYY-MM-DD');
  return moistureIndex.multiply(waterMask).multiply(urbanMask)
  .rename('SoilMoisture_DES')
  .copyProperties(image,['system:time_start'])
  .set('date',ee.String(dateFormatted));
  
});

Map.addLayer(soilMoistureDescending.filterDate('2020','2024').toBands().clip(studyRegion),{},'Soil Moisture DEscending',false);

// 9. Define a Sub-region for Time Series Analysis (TSA)
var validationAreaCoords = [
[69.85965955773197, 23.590220177327705],
           [69.85965955773197, 23.56001206506899],
           [69.90360487023197, 23.56001206506899],
           [69.90360487023197, 23.590220177327705]
];

var validationArea=ee.Geometry.Polygon(validationAreaCoords);
Map.addLayer(validationArea,{},'ValidationArea');

// 10. Generate Soil Moisture Time Series Chart
print(ui.Chart.image.series({
  imageCollection: soilMoistureAscending,
  region: validationArea,
  reducer: ee.Reducer.mean(),
  scale: 30,
  xProperty: 'system:time_start'
}).setOptions({
   title: 'Soil Moisture Time Series (Ascending Orbit)',
  hAxis: { title: 'Year', format: 'YYYY', gridlines: { count: 8 } },
  vAxis: { title: 'Soil Moisture Index (0-1)', minValue: 0, maxValue: 1, gridlines: { count: 5 } },
  series: { 0: { color: '#1E90FF', lineWidth: 3, pointSize: 5 } },
  trendlines: { 0: { color: 'black', lineWidth: 1, opacity: 0.5, type: 'linear' } },
  backgroundColor: '#f5f5f5',
  legend: { position: 'top' }
}));

print(ui.Chart.image.series({
  imageCollection: soilMoistureDescending,
  region: validationArea,
  reducer: ee.Reducer.mean(),
  scale: 30,
  xProperty: 'system:time_start'
}).setOptions({
   title: 'Soil Moisture Time Series (Descending Orbit)',
  hAxis: { title: 'Year', format: 'YYYY', gridlines: { count: 8 } },
  vAxis: { title: 'Soil Moisture Index (0-1)', minValue: 0, maxValue: 1, gridlines: { count: 5 } },
  series: { 0: { color: '#1E90FF', lineWidth: 3, pointSize: 5 } },
  trendlines: { 0: { color: 'black', lineWidth: 1, opacity: 0.5, type: 'linear' } },
  backgroundColor: '#f5f5f5',
  legend: { position: 'top' }
}));

// 12. Export Processed Soil Moisture Data to Google Drive
Export.image.toDrive({
  image: soilMoistureAscending.filterDate('2020', '2024').toBands().clip(studyRegion),
  description: 'SoilMoisture_Descending_2020_2024',
  scale: 10,
  region: studyRegion,
  crs: 'EPSG:4326',
  folder: 'SoilMoisture_Data',
  maxPixels: 1e13
});

// 12. Export Processed Soil Moisture Data to Google Drive
Export.image.toDrive({
  image: soilMoistureDescending.filterDate('2020', '2024').toBands().clip(studyRegion),
  description: 'SoilMoisture_Descending_2020_2024',
  scale: 10,
  region: studyRegion,
  crs: 'EPSG:4326',
  folder: 'SoilMoisture_Data',
  maxPixels: 1e13
});
