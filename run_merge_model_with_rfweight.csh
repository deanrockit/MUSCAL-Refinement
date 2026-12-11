#!/bin/tcsh

conda activate pygmt-env
set exe = merge_model_with_rfweight.py


set ncf_bg = model_canvas_filled.nc
set ncf_hr = model_LinThurber_filled.nc
set ncf_rf = refinement_weight_LinThurber_I2.5PT5MD50Wa35Wb30.nc
set ncf_out = model_canvas_LinThurber_I2.5PT5MD50Wa35Wb30.nc

#NorCal range
set lon_min = -125.0
set lon_max = -118.0
set lat_min = 36.0
set lat_max = 42.5
set dep_min = 0.
set dep_max = 50000.
set dll = 0.05
set dz = 100
set taper_h_km = 40.
set taper_v_km = 5.
set min_hr_dep_km = 0.
set max_hr_dep_km = 25.

python3 $exe $ncf_bg $ncf_hr $ncf_rf $ncf_out $lon_min $lon_max $lat_min $lat_max $dep_min $dep_max $dll $dz $taper_h_km $taper_v_km $min_hr_dep_km $max_hr_dep_km
