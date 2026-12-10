!***********************************************************************
!     Modules PRMS_MODULE and GSFMODFLOW
!***********************************************************************
      MODULE PRMS_MODULE
      USE PRMS_CONSTANTS
      IMPLICIT NONE
      character(LEN=*), parameter :: &
     &          EQULS = '=========================================================================='
      character(len=*), parameter :: MODDESC = 'PRMS Computation Order'
      character(len=11), parameter :: MODNAME = 'gsflow_prms'
      character(len=*), parameter :: MODEL_NAME = 'GSFLOW-USG' !USG = Un-Structured Grids
      character(len=*), parameter :: MODEL_versn = '1.0.0 10/15/2026'
      character(len=*), parameter :: GSFLOW_versn = '1.0.0 10/15/2026'
      character(len=*), parameter :: PRMS_versn = '6.1.0 07/01/2026'
      character(len=*), parameter :: PRMS_versn_date = '07/01/2026'
      character(len=*), parameter :: githash = 'Source commit is the git revision of this tree'
      character(len=*), parameter :: Version_read_control_file = '2026-03-12'
      character(len=*), parameter :: Version_read_parameter_file = '2025-09-01'
      character(len=*), parameter :: Version_read_data_file = '2023-06-02'
      CHARACTER(LEN=8), SAVE :: Process
! Dimensions
      INTEGER, SAVE :: Nratetbl, Nwateruse, Nexternal, Nconsumed, Npoigages, Ncascade, Ncascdgw, Ncbh
      INTEGER, SAVE :: Nhru, Nssr, Ngw, Nsub, Nhrucell, Nlake, Ngwcell, Nlake_hrus, Nmonths
      INTEGER, SAVE :: Ntemp, Nrain, Nsol, Nsegment, Ndepl, Nobs, Nevap, Ndeplval, Nmap2hru, Nmap, Nsnow
      INTEGER, SAVE :: NLAKES_MF, Nreach, Nlakeelev, Nwind, Nhumid, Nstreamtemp, Nlapse, eleven
! Global
      ! Model (0=GSFLOW; 1=PRMS; 2=MODFLOW)
      INTEGER, SAVE :: Model, Process_flag, Call_cascade
      INTEGER, SAVE :: Start_year, Start_month, Start_day, End_year, End_month, End_day
      INTEGER, SAVE :: Transp_flag, Sroff_flag, Solrad_flag, Et_flag, zero_potet_flag
      INTEGER, SAVE :: Climate_temp_flag, Climate_precip_flag, Climate_potet_flag, Climate_transp_flag
      INTEGER, SAVE :: Lake_route_flag, Strmflow_flag, Stream_order_flag
      INTEGER, SAVE :: Temp_flag, Precip_flag, Climate_hru_flag, Climate_swrad_flag
      INTEGER, SAVE :: Precip_combined_flag, Temp_combined_flag, Muskingum_flag
      INTEGER, SAVE :: Inputerror_flag, Timestep
      INTEGER, SAVE :: Humidity_cbh_flag, Windspeed_cbh_flag, Albedo_cbh_flag, Cloud_cover_cbh_flag
      INTEGER, SAVE :: bias_adjust_flag
      INTEGER, SAVE :: PRMS_flag, GSFLOW_flag, MODFLOW_flag, PRMS_only, Gsf_unt
      INTEGER, SAVE :: Have_lakes, Grid_flag, AG_flag, gwflow_flag !, Ag_package
      INTEGER, SAVE :: Canopy_iter, irrigated_area_cbh_flag, AET_cbh_flag, PET_cbh_flag
      INTEGER, SAVE :: PRMS_output_unit, Restart_inunit, Restart_outunit
      INTEGER, SAVE :: Dynamic_flag, Water_use_flag, Soilzone_add_water_use
      INTEGER, SAVE :: Elapsed_time_start(8), Elapsed_time_end(8), Elapsed_time_minutes
      INTEGER, SAVE :: Nowyear, Nowmonth, Nowday
      INTEGER, SAVE :: Gwr_transfer_water_use, Gwr_add_water_use
      INTEGER, SAVE :: Lake_transfer_water_use, Lake_add_water_use
      REAL, SAVE :: Execution_time_start, Execution_time_end, Elapsed_time
      INTEGER, SAVE :: Dynamic_soil_flag
      INTEGER, SAVE :: mf_timestep, startday, endday, Number_timesteps, timestep_start_flag
      INTEGER, SAVE :: num_words_command_line
      INTEGER, SAVE, ALLOCATABLE :: activeHru_inactiveCell(:)
      character(LEN=MAXCMDLINE_LENGTH) command_line
!   Declared Variables
      INTEGER, SAVE :: Kkiter
!   Declared Variables for DPRST agriculture computations
!      REAL, SAVE, ALLOCATABLE :: Dprst_ag_transfer(:), Dprst_ag_gain(:), Hru_ag_irr(:)
!   Declared Parameters
      INTEGER, SAVE :: Mxsziter
      INTEGER, SAVE, ALLOCATABLE :: Gvr_cell_id(:), Hru_type(:)
      REAL, SAVE, ALLOCATABLE :: Gvr_cell_pct(:)
! Precip_flag (1=precip_1sta; 2=precip_laps; 3=precip_dist2; 5=ide_dist; 6=xyz_dist; 7=climate_hru; 9=precip_map
! Temp_flag (1=temp_1sta; 2=temp_laps; 3=temp_dist2; 5=ide_dist; 6=xyz_dist; 7=climate_hru; 8=temp_sta; 9=temp_map
! Control parameters
      INTEGER, SAVE :: Starttime(6), Endtime(6)
      INTEGER, SAVE :: Print_debug, MapOutON_OFF, CsvON_OFF, Dprst_flag, Subbasin_flag, Parameter_check_flag
      INTEGER, SAVE :: Init_vars_from_file, Save_vars_to_file, Orad_flag, Cascade_flag, Cascadegw_flag
      INTEGER, SAVE :: NhruOutON_OFF, Gwr_swale_flag, NsubOutON_OFF, BasinOutON_OFF, NsegmentOutON_OFF
      INTEGER, SAVE :: Stream_temp_flag, Strmtemp_humidity_flag, Stream_temp_shade_flag
      INTEGER, SAVE :: Prms_warmup, statsON_OFF, gw2dprst_swale_flag
      INTEGER, SAVE :: Frozen_flag, Glacier_flag, one_subbasin_flag
      INTEGER, SAVE :: PRMS_land_iteration_flag, Iter_aet_flag, text_restart_flag
      INTEGER, SAVE :: Dyn_ag_frac_flag, Dyn_ag_soil_flag, activeHRU_inactiveCELL_flag !, irrigation_apply_flag
      INTEGER, SAVE :: Dprst_add_water_use, Dprst_transfer_water_use
      INTEGER, SAVE :: Snarea_curve_flag, Soilzone_aet_flag, snow_cloudcover_flag, soilzone_replenish_flag
      INTEGER, SAVE :: seg2hru_flag, snow_flag, forcing_check_flag, canopy_flag, capgrav_fill_flag
      CHARACTER(LEN=MAXFILE_LENGTH), SAVE :: Model_output_file, Var_init_file, Var_save_file
      CHARACTER(LEN=MAXFILE_LENGTH), SAVE :: Gsflow_output_file, selectDatesFileName, Data_file, Stat_var_file
      CHARACTER(LEN=MAXFILE_LENGTH), SAVE :: Csv_output_file, Model_control_file, Param_file
      CHARACTER(LEN=MAXFILE_LENGTH), SAVE :: mappingFileName, xyFileName
      CHARACTER(LEN=MAXCONTROL_LENGTH), SAVE :: Temp_module, Srunoff_module, Et_module
      CHARACTER(LEN=MAXCONTROL_LENGTH), SAVE :: Strmflow_module, Transp_module
      CHARACTER(LEN=MAXCONTROL_LENGTH), SAVE :: Model_mode, Precip_module, Solrad_module
      CHARACTER(LEN=11), SAVE :: Soilzone_module
      CHARACTER(LEN=MAXCONTROL_LENGTH), SAVE :: irrigated_area_module, AET_module, PET_ag_module
      INTEGER, SAVE :: Dyn_imperv_flag, Dyn_intcp_flag, Dyn_covden_flag, Dyn_covtype_flag, Dyn_transp_flag, Dyn_potet_flag
      INTEGER, SAVE :: Dyn_soil_flag, Dyn_radtrncf_flag, Dyn_dprst_flag,  Dprst_transferON_OFF
      INTEGER, SAVE :: Dyn_snareathresh_flag
      INTEGER, SAVE :: Dyn_sro2dprst_perv_flag, Dyn_sro2dprst_imperv_flag, Dyn_fallfrost_flag, Dyn_springfrost_flag
      INTEGER, SAVE :: Gwr_transferON_OFF, External_transferON_OFF, Segment_transferON_OFF, Lake_transferON_OFF
      INTEGER, SAVE :: Gsf_rpt, Rpt_days
      INTEGER, SAVE :: print_parameter_file_flag, param_out_unit, var_out_unit, param_file_unit, documentation_files_flag
      INTEGER, SAVE :: Have_swales
      END MODULE PRMS_MODULE

    MODULE GSFMODFLOW
      USE PRMS_CONSTANTS, ONLY: MAXFILE_LENGTH
      IMPLICIT NONE
!   Local Variables
      character(len=*), parameter :: MODDESC = 'GSFLOW MODFLOW main'
      character(len=14), parameter :: MODNAME = 'gsflow_modflow'
      character(len=*), parameter :: Version_gsflow_usg='2026-05-06'
      character(len=*), parameter :: MODDESC_UZF = 'UZF Package'
      character(len=*), parameter :: MODDESC_SFR = 'SFR Package'
      character(len=*), parameter :: MODDESC_LAK = 'LAK Package'
!      character(len=*), parameter :: MODNAME_UZF = 'gwf2uzf1_NWT'
      character(len=*), parameter :: MODNAME_SFR = 'gwf2sfr7u'
      character(len=*), parameter :: MODNAME_LAK = 'gwf2lak7u'
!      character(len=*), parameter :: Version_uzf = '2022-10-18'
      character(len=*), parameter :: Version_sfr = '2026-02-01'
      character(len=*), parameter :: Version_lak = '2026-02-01'
      INTEGER, PARAMETER :: ITDIM = 80
      INTEGER, SAVE :: Convfail_cnt, Steady_state, Ncells, Gsflag
      INTEGER, SAVE :: KKPER, NSOL, IOUTS
      INTEGER, SAVE :: AGCONVERGE
      INTEGER, SAVE :: KSTP, KKSTP, IERR, Max_iters, Itreal
      INTEGER, SAVE :: Mfiter_cnt(ITDIM), Iter_cnt(ITDIM), Iterations
      INTEGER, SAVE :: Szcheck, Sziters, INUNIT, KPER, NCVGERR
      INTEGER, SAVE :: Max_sziters, Maxgziter, ITREAL2, mf_julday
      INTEGER,save :: IDOFLOW, ICNVG, STOPER, ISTRFIN, ISTRFINKP
!      INTEGER, SAVE, ALLOCATABLE :: Gwc_col(:), Gwc_row(:)
      DOUBLE PRECISION, SAVE :: Delt_save
      INTEGER, SAVE, ALLOCATABLE :: Stress_dates(:)
      INTEGER, SAVE :: Modflow_skip_stress, Kkper_new
      INTEGER, SAVE :: Modflow_skip_time_step, Name_cmdline
      DOUBLE PRECISION, SAVE :: Modflow_time_in_stress, Modflow_skip_time
      DOUBLE PRECISION, SAVE :: Mft_to_sec, Totalarea_mf
      DOUBLE PRECISION, SAVE :: Mfl2_to_acre, Mfl3_to_ft3, Sfr_conv
      DOUBLE PRECISION, SAVE :: Acre_inches_to_mfl3, Mfl3t_to_cfs, MFQ_to_inch_acres
      DOUBLE PRECISION, SAVE :: Mft_to_days, Mfl_to_inch, Mfl_to_inch_delt
      DOUBLE PRECISION, SAVE :: mfstrt_jul  !RGN to get MF to stop at End_time for MODFLOW only
      !DOUBLE PRECISION, SAVE, ALLOCATABLE :: Mfq2inch_conv(:)
      REAL, SAVE, ALLOCATABLE :: Cellarea(:)
      !REAL, SAVE, ALLOCATABLE :: Mfvol2inch_conv(:)
      INTEGER, SAVE :: Stopcount
      REAL(8), DIMENSION(5) :: DIVS
!-------ASSIGN VERSION NUMBER AND DATE
      character(len=*), parameter :: VERSION = '1.0.0 10/15/2026'
      character(len=*), parameter :: MFVNAM = 'USG-TRANSPORT' !USG = Un-Structured Grids
      INTEGER, SAVE :: IBDT(8)
!   Control Parameters
      INTEGER, SAVE :: Modflow_time_zero(6)
      CHARACTER(LEN=MAXFILE_LENGTH), SAVE :: Modflow_name
    END MODULE GSFMODFLOW

      MODULE GSFIUNIT
      logical, save :: UZF_active, SFR_active, WELL_active, LAKE_active, BCT_active, NWT_active, GAGE_active
      integer, save :: UZF_unit, SFR_unit, WELL_unit, LAKE_unit, BCT_unit, NWT_unit, GAGE_unit, RES_unit
      logical, save :: BCF_active, LPF_active, DRN_active, RCH_active, EVT_active, RIV_active, HUF2_active
      integer, save :: BCF_unit, LPF_unit, DRN_unit, RCH_unit, EVT_unit, RIV_unit, HUF2_unit, EVS_unit
      logical, save :: ETS_active, MNW2_active, GWT_active, SMS_active, TVM_active, CHD_active, GHB_active
      integer, save :: ETS_unit, MNW2_unit, GWT_unit, SMS_unit, TVM_unit, CHD_unit, GHB_unit, OC_unit
      logical, save :: STR_active, SWR_active, DRT_active, CLN_active, DE4_active, PVAL_active, RES_active
      integer, save :: STR_unit, SWR_unit, DRT_unit, CLN_unit, DE4_unit, PVAL_unit, GNC_unit, DIS_unit
      integer, save :: ZONE_unit, MULT_unit, SGB_unit, DPT_unit, PCB_unit, DDF_unit, FHB_unit, DPF_unit
      logical, save :: DPT_active, SGB_active, PCB_active, DPF_active, FHB_active, EVS_active, TIB_active
      integer, save :: RTS_unit, TIB_unit, IBS_unit, HFB_unit, DISU_unit, HOB_unit, DROB_unit
      logical, save :: IBS_active, HFB_active, HOB_active, DROB_active, RVOB_active, GBOB_active, DDF_active
      integer, save :: RVOB_unit, GBOB_unit, CHOB_unit, QRT_unit, HYD_unit, MDT_unit, LVDA_unit
      logical, save :: CHOB_active, QRT_active, MNW1_active, MNWI_active, SUB_active, SWT_active, FMP_active
      integer, save :: LMT_unit, MNW1_unit, MNWI_unit, KDEP_unit, SUB_unit, SWT_unit, FMP_unit, UPW_unit
      logical, save :: UPW_active, SWI_active, AG_active, SIP_active, PCG_active, LMG_active, MDT_active
      logical, save :: HYD_active, LMT_active, DPR_active, STOB_active, SYF_active
      integer, save :: SWI_unit, AG_unit, STOB_unit, SIP_unit, PCG_unit, LMG_unit
      integer, save :: IRED_unit, IWRT_unit, SYF_unit, GFB_unit, GMG_unit
      logical, save :: IWRT_active, IRED_active
      logical, save :: GFD_active, PCGN_active, CFP_active, GMG_active, GWM_active
      logical, save :: GNC_active
      integer, save :: GFD_unit, PCGN_unit, CFP_unit, GWM_unit
    
      CHARACTER*4, save :: solver

      END MODULE GSFIUNIT

