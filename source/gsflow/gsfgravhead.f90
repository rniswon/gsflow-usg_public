!***********************************************************************
!     Shared gravity-reservoir depth for PRMS soilzone and MODFLOW UZF
!     Kept in its own file so soilzone can USE it without a circular
!     dependency on gsflow_prms2usg (which USEs PRMS_SOILZONE).
!***********************************************************************
      MODULE GSFGRAVHEAD
      IMPLICIT NONE
!     Gravity-reservoir water depth after groundwater discharge is added
!     and before interflow and ssr2gw remove it. Inches, one value per GVR.
!     The discharge in that depth is from the previous outer iteration.
      REAL, SAVE, ALLOCATABLE :: Grav_uz_depth(:)
!     Same depth, area-weighted onto each groundwater node, in MODFLOW
!     length. Added to the land-surface elevation to form the soil-zone head.
      DOUBLE PRECISION, SAVE, ALLOCATABLE :: Soil_head_depth(:)
      END MODULE GSFGRAVHEAD
