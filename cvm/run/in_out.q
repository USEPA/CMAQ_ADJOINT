 if [ $?EMISpath2 ]; then
    export EMIS_SUP=$EMISpath2/$EMISfile2
    if [ ! -e $EMIS_SUP ]; then
       echo " $EMIS_SUP not used "
       fi
    fi 

 if [ $?TR_DVpath ]; then
    export DEPV_TRAC_1=$TR_DVpath/$TR_DVfile
    if [ ! -e $DEPV_TRAC_1 ]; then
       echo " $DEPV_TRAC_1 not found "
       exit 1
       fi
   fi 

 if [ $?TR_EMpath ]; then
    export EMIS_TRAC_1=$TR_EMpath/$TR_EMfile
    if [ ! -e $EMIS_TRAC_1 ]; then
       echo " $EMIS_TRAC_1 not found "
       exit 1
       fi
    fi

# for OCEAN file ...

 if [ $?OCEANpath ]; then
    export OCEAN_1=$OCEANpath/$OCEANfile
    if [ ! -e $OCEAN_1 ]; then
       echo  " $OCEAN_1 not found "
       exit 1
       fi
    fi

 export EMIS_1=$EMISpath/$EMISfile
 export INIT_GASC_1=$GC_ICpath/$GC_ICfile
 export BNDY_GASC_1=$GC_BCpath/$GC_BCfile
 export INIT_AERO_1=$AE_ICpath/$AE_ICfile
 export BNDY_AERO_1=$AE_BCpath/$AE_BCfile
 export INIT_NONR_1=$NR_ICpath/$NR_ICfile
 export BNDY_NONR_1=$NR_BCpath/$NR_BCfile
 export INIT_TRAC_1=$TR_ICpath/$TR_ICfile
 export BNDY_TRAC_1=$TR_BCpath/$TR_BCfile

 export GRID_DOT_2D=$METpath/$GD2file
 export GRID_CRO_2D=$METpath/$GC2file
 export MET_CRO_2D=$METpath/$MC2file
 export MET_DOT_3D=$METpath/$MD3file
 export MET_CRO_3D=$METpath/$MC3file
 export MET_BDY_3D=$METpath/$MB3file
 export LAYER_FILE=$METpath/$MC3file
 export XJ_DATA=$JVALpath/$JVALfile

 flist="$EMIS_1
        $INIT_GASC_1
        $BNDY_GASC_1
        $INIT_AERO_1
        $BNDY_AERO_1
        $INIT_NONR_1
        $BNDY_NONR_1
        $INIT_TRAC_1
        $BNDY_TRAC_1
        $GRID_DOT_2D
        $GRID_CRO_2D
        $MET_CRO_2D
        $MET_DOT_3D
        $MET_CRO_3D
        $MET_BDY_3D
        $LAYER_FILE
        $XJ_DATA"

 for file in $flist; do
    if [ ! -e $file ]; then
       echo " $file not found "
       exit 1
    fi
 done 

# out.q
# action if the output files already exist ...
 export CTM_CONC_1="$OUTDIR/$CONCfile -v"
 export A_CONC_1="$OUTDIR/$ACONCfile -v"
 export S_CGRID="$OUTDIR/$CGRIDfile -v"
 export S_SGRID="$OUTDIR/$SGRIDfile -v"
 export CTM_DRY_DEP_1="$OUTDIR/$DD1file -v"
 export CTM_WET_DEP_1="$OUTDIR/$WD1file -v"
 export CTM_WET_DEP_2="$OUTDIR/$WD2file -v"
 export CTM_SSEMIS_1="$OUTDIR/$SS1file -v"
 export CTM_VIS_1="$OUTDIR/$AV1file -v"
 export CTM_DIAM_1="$OUTDIR/$AD1file -v"
 export CTM_IPR_1="$OUTDIR/$PA1file -v"
 export CTM_IPR_2="$OUTDIR/$PA2file -v"
 export CTM_IPR_3="$OUTDIR/$PA3file -v"
 export CTM_IRR_1="$OUTDIR/$IRR1file -v"
 export CTM_IRR_2="$OUTDIR/$IRR2file -v"
 export CTM_IRR_3="$OUTDIR/$IRR3file -v"
 export CTM_RJ_1="$OUTDIR/$RJ1file -v"
 export CTM_RJ_2="$OUTDIR/$RJ2file -v"

 flist="$CTM_CONC_1
        $A_CONC_1
        $CTM_DRY_DEP_1
        $CTM_WET_DEP_1
        $CTM_WET_DEP_2
        $CTM_SSEMIS_1
        $CTM_VIS_1
        $CTM_DIAM_1
        $CTM_IPR_1
        $CTM_IPR_2
        $CTM_IPR_3
        $CTM_IRR_1
        $CTM_IRR_2
        $CTM_IRR_3
        $CTM_RJ_1
        $CTM_RJ_2"

 for file in $flist; do
    if [ $file != '-v' ]; then
       if [ -e $file ]; then
          echo " $file already exists"
          /bin/rm $file
       fi
    fi
 done
