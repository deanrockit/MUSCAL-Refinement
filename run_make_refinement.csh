#!/bin/tcsh

conda activate pygmt-env
set exe = make_refinement_weight.py


set fpath_ref = evtcomb_xi_dh150_topo_canvas.csv
set fpath = evtcomb_xi_dh150_topo_canvas_LinThurber.csv
set modnm = LinThurber
set idwpower = 2.5
set prctile_thre = 5
set Wa_km = 35
set Wb_km = 30
set bndf = (outline_LinThurber_ll.dat)


set max_dist_km = 50
set Ndp_min = 2


set wnm = I${idwpower}PT${prctile_thre}MD${max_dist_km}Wa${Wa_km}Wb${Wb_km}
set outncf_fitchg = fitchg_${modnm}_${wnm}.nc
set outncf_weight = refinement_weight_${modnm}_${wnm}.nc
set opfn = fig_fitchg_weight_${modnm}_${wnm}.png
rm $opfn $outncf_weight $outncf_fitchg
python3 $exe $fpath_ref $fpath $Ndp_min $idwpower $max_dist_km $prctile_thre $Wa_km $Wb_km $outncf_fitchg $outncf_weight $bndf $opfn
