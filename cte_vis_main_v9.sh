iout=1        # 1 for Detailed output, not recommended in loop mode
iarch=1       # Archive: iarch=1: sauve les données de l'expérience
ihydro=1     # Hydrostatic ihydro=0 1 (Hyd, non-hydro);
#depth=(/0.3162,0.4472,0.7071,1.,1.4142,2.,2.8283/)
#depth=(/0.125,0.2500,0.5000,1.,2.,4.,6.,8.,10./) Froude since vh
iblyr=3      # Should control the boundary layer depth, not used yet in v8 
#slope=(/0.01,0.05,0.1,0.2,0.3,0.5,0.75,1./)
#rou=(/0.025,0.05,0.1,0.2,0.5/)
iro=2        # Roughness length factor times lambda (version > f)
#rml=(/0.005,0.01,0.02,0.035,0.05/)
iode=7        # Distance at which the viscous itegrations start
iversion=9    # Program version

make clean

iric=8        # Richardson  
declare -a tab_zj=("0.01" "0.05" "0.1"   "0.2"   "0.3" "0.5"  "1.0" "1.5"  "2."   "4")    # iric 
idel=0        # Increment for outside stratification
declare -a tab_dj=("0.0"  "0.5"  "1"     "1.25"  "1.7" "1.8"  "1.9" "-1.4" "-1.9" "-3.9") # idel
islope=2      # Slope parameter 2 Pour 0.5
declare -a tab_sl=("0.01" "0.05"  "0.1"   "0.15"   "0.25" "0.5" "1.0" "1.25" "1.5"  "2")    # islope
iblyr=3      # Boundary layer depth
declare -a tab_bl=("0.25" "0.5"  "0.75" "1." "1.5" "2.0" "3.0" "4.0" "5." "10.")    # iblyr
inn=3         #  Inner layer depth (5 pour 0.1)
declare -a tab_dl=("0.01" "0.02" "0.03" "0.05" "0.075" "0.1" "0.15")                      # inn

#echo "tab_zj[@]: ${tab_zj[$iric]}"
echo 'J, DJ,S,delta:' "${tab_zj[$iric]}, ${tab_dj[$idel]}, ${tab_sl[$islope]}, ${tab_dl[$inn]}" 

cat <<EOF0 > namelist.nml
&aymeric
iout=1    ! Gere les entrees sorties
hydro=1  ! 0 impose l'approximation hydrostatique
zric=${tab_zj[$iric]}    ! Richardson à la surface
dric=${tab_dj[$idel]} ! Contrast surface versus infinite stratification 
zvisc=7.0 ! Demarrage de l'integration numerique de la couche intérieure
zbly=${tab_bl[$iblyr]} !  ! Epaisseur de couche limite
ridge=${tab_sl[$islope]} ! Pente de la montagne 
zrou=0.03 !   Longueur de rugosité
zmix=${tab_dl[$inn]}  !   Longueur de mélange (valeur limite... O.03) Inner layer depth after v7
/
EOF0

res_dir=resl_v${iversion}
xmg_dir=${res_dir}/xmgr
#rsl_dir=${res_dir}/data
idl_dir=${res_dir}/data_2D
mkdir ../${res_dir} 
mkdir ../${idl_dir}
mkdir ../${xmg_dir}
#mkdir ../${rsl_dir}

if [ $iout = 0 ]; then
echo Here?
iarch=0
fi

echo iarch? $iarch

\rm mon_obu_main *.mod *.o *.f
ln -s  ../f90_prog/cte_vis_main_v$iversion.f90 mon_obu_main.f
ln -s  ../f90_prog/cte_vis_subs_v$iversion.f90 mon_obu_subs.f
set -e
make


#\rm mon_obu_main.f mon_obu_subs.f
set +e
#\rm ../${idl_dir}/*.dat
#\rm ../${xmg_dir}/*.dat
set -e

./mon_obu_main 

exp=H${ihydro}_S${islope}_L${inn}_D${iblyr}_J${iric}_DJ${idel}
if [ $iarch = 1 ]; then
#  mv back_prof.dat ../${xmg_dir}/${exp}_back_prof.dat
#  mv scor_para.dat ../${xmg_dir}/${exp}_scor_para.dat
#  mv tais_kall.dat ../${xmg_dir}/${exp}_tais_kall.dat
#  mv fofk_func.dat ../${xmg_dir}/${exp}_fofk_func.dat
#  mv visc_sols.dat ../${xmg_dir}/${exp}_visc_sols.dat
#  mv Refl_Tanh.dat ../${xmg_dir}/${exp}_Refl_Tanh.dat
#  mv strs_prof.dat ../${xmg_dir}/${exp}_strs_prof.dat
#  mv uwbpr_sol.dat ../${xmg_dir}/${exp}_uwbpr_sol.dat
#  mv FZ.dat ../${xmg_dir}/${exp}_FZ.dat
#  mv spec_vitw.dat ../${xmg_dir}/${exp}_spec_vitw.dat
#  mv vitw_blyr.dat ../${xmg_dir}/${exp}_vitw_blyr.dat
   mv drag_wavn.dat ../${xmg_dir}/${exp}_drag_wavn.dat
   mv strs_wavn.dat ../${xmg_dir}/${exp}_strs_wavn.dat
#  mv strs_norm.dat ../${xmg_dir}/${exp}_strs_norm.dat
   mv idl_plot.dat ../${idl_dir}/${exp}.dat
#  \rm *.dat
#  xmgrace ../${xmg_dir}/${exp}_Refl_Tanh.dat &
#  xmgrace ../${xmg_dir}/${exp}_drag_wavn.dat &
  echo 'Experience Completed, Name: ' $exp
else
#    xmgrace Refl_Tanh.dat  &
#    xmgrace visc_sols.dat -par ../xmgr/forcd_sols.par &
#    xmgrace forcd_sols.dat -par ../xmgr/forcd_sols.par &
#    xmgrace back_prof.dat &
#     xmgrace homo_sols.dat -par ../xmgr/homo_vitw.par &
#    xmgrace -nxy fofk_func.dat -par ../xmgr/fofk_func.par &
#    xmgrace -nxy strs_wavn.dat  &
#      xmgrace  FZ.dat -par ../xmgr/FZ.par &
#      xmgrace  strs_wavn.dat -par ../xmgr/strs_wavn.par &
#     xmgrace forcd_sols.dat -par ../xmgr/forcd_sols.par &
#   \rm *.dat
# xmgrace vitw_blyr.dat &
# xmgrace -nxy Refl_Tanh.dat spec_vitw.dat  &
#  mv drag_wavn.dat ../${xmg_dir}/${exp}_drag_wavn.dat
echo else
fi

#done
# xmgrace ../${xmg_dir}/C*drag_wavn.dat -par ../${xmg_dir}/drag_wavn.par
#cat  54_* > ../${rsl_dir}/mdrag_J${iric}H${ihydro}V${ishear}R${iro}L${iml}.dat
#\rm 54*
#cat  56_* > ../${rsl_dir}/ratio_J${iric}H${ihydro}V${ishear}R${iro}L${iml}.dat
#\rm 56*
