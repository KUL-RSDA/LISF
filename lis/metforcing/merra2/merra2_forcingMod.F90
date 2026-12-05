!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
module merra2_forcingMod
!BOP
! !MODULE: merra2_forcingMod
!
! !DESCRIPTION:
!  This module contains variables and data structures that are used
!  for the implementation of the MERRA2 forcing data.
!  The data is global 1 degree dataset in latlon
!  projection, and at 1 hourly intervals. The derived
!  data type {\tt merra2\_struc}
!  includes the variables that specify the runtime options, and the
!  weights and neighbor information to be used for spatial interpolation.
!  They are described below:
!  \begin{description}
!  \item[ncold]
!    Number of columns (along the east west dimension) for the input data
!  \item[nrold]
!    Number of rows (along the north south dimension) for the input data
!  \item[nmif]
!    Number of forcing variables in the ECMWF data
!  \item[merra2time1]
!    The nearest, previous 1 hour instance of the incoming
!    data (as a real time).
!  \item[merra2time2]
!    The nearest, next 1 hour instance of the incoming
!    data (as a real time).
!  \item[merra2dir]
!    Directory containing the input data
!  \item[mi]
!    Number of points in the input grid
!  \item[n111,n121,n211,n221]
!    Arrays containing the neighbor information of the input grid
!    for each grid point in LIS, for bilinear interpolation.
!  \item[w111,w121,w211,w221]
!    Arrays containing the weights of the input grid
!    for each grid point in LIS, for bilinear interpolation.
!  \item[n122,n122,n212,n222]
!    Arrays containing the neighbor information of the input grid
!    for each grid point in LIS, for conservative interpolation.
!  \item[w112,w122,w212,w222]
!    Arrays containing the weights of the input grid
!    for each grid point in LIS, for conservative interpolation.
!  \item[n113]
!    Arrays containing the neighbor information of the input grid
!    for each grid point in LIS, for n. neighbor interpolation.
!  \item[findtime1, findtime2]
!   boolean flags to indicate which time is to be read for
!   temporal interpolation.
!  \end{description}
!
! !USES:
  use LIS_constantsMod, only : LIS_CONST_PATH_LEN
  implicit none

  PRIVATE
!-----------------------------------------------------------------------------
! !PUBLIC MEMBER FUNCTIONS:
!-----------------------------------------------------------------------------
  public :: init_merra2      !defines the native resolution of
                             !the input data
!-----------------------------------------------------------------------------
! !PUBLIC TYPES:
!-----------------------------------------------------------------------------
  public :: merra2_struc

!EOP
  type, public ::  merra2_type_dec
     real         :: ts
     integer      :: ncold, nrold
     character(len=LIS_CONST_PATH_LEN) :: merra2dir   !MERRA2 Forcing Directory
     real*8       :: merra2time1,merra2time2
     logical      :: reset_flag

     integer                :: mi
     ! Box of the MERRA-2 grid (columns c0:c1, rows r0:r1) that holds every input
     ! point the spatial interpolation of this process uses: read_merra2 reads
     ! only this box (see merra2_input_box)
     integer                :: c0, c1, r0, r1
     ! Union of the boxes of all processes: the box the master process reads and
     ! broadcasts (see merra2_get_box in read_merra2)
     integer                :: cg0, cg1, rg0, rg1
     integer, allocatable   :: n111(:)
     integer, allocatable   :: n121(:)
     integer, allocatable   :: n211(:)
     integer, allocatable   :: n221(:)
     real, allocatable      :: w111(:),w121(:)
     real, allocatable      :: w211(:),w221(:)

     integer, allocatable   :: n112(:,:)
     integer, allocatable   :: n122(:,:)
     integer, allocatable   :: n212(:,:)
     integer, allocatable   :: n222(:,:)
     real, allocatable      :: w112(:,:),w122(:,:)
     real, allocatable      :: w212(:,:),w222(:,:)
     integer, allocatable   :: n113(:)
     integer                :: findtime1, findtime2
     logical                :: startFlag, dayFlag
     real, allocatable      :: merraforc1(:,:,:,:), merraforc2(:,:,:,:)

     integer            :: nvars
     integer            :: uselml
     integer            :: usecorr

     real*8             :: ringtime
     
     integer            :: nIter, st_iterid,en_iterid

     real, allocatable :: metdata1(:,:,:) 
     real, allocatable :: metdata2(:,:,:) 

     integer                 :: usescalef
     integer                 :: usepcpsampling
     integer                 :: pcpscal_cmo
     integer                 :: use2mwind
     character(len=LIS_CONST_PATH_LEN) :: scaleffile
     integer                 :: nbins
     real, allocatable       :: refxrange(:,:,:,:)
     real, allocatable       :: refcdf(:,:,:,:)
     real, allocatable       :: refmean(:,:,:)
     real, allocatable       :: refmean_ip(:)
     real, allocatable       :: refstdev(:,:,:)
     real, allocatable       :: refstdev_ip(:)
     real, allocatable       :: merraxrange(:,:,:,:)
     real, allocatable       :: merracdf(:,:,:,:)
     integer, allocatable    :: rseed(:,:)
  end type merra2_type_dec

  type(merra2_type_dec), allocatable :: merra2_struc(:)

contains

!BOP
!
! !ROUTINE: init_merra2
! \label{init_merra2}
!
! !REVISION HISTORY:
! 18 Mar 2015: James Geiger, initial code (based on merra-land)
!
! !INTERFACE:
  subroutine init_merra2(findex)

! !USES:
    use LIS_coreMod
    use LIS_timeMgrMod
    use LIS_logMod
    use LIS_spatialDownscalingMod, only : LIS_init_pcpclimo_native
    use LIS_forecastMod

    implicit none
! !AGRUMENTS:
    integer, intent(in) :: findex
!
! !DESCRIPTION:
!  Defines the native resolution of the input forcing for MERRA2
!  data. The grid description arrays are based on the decoding
!  schemes used by NCEP and followed in the LIS interpolation
!  schemes (see Section~\ref{interp}).
!
!  The routines invoked are:
!  \begin{description}
!   \item[readcrd\_merra2](\ref{readcrd_merra2}) \newline
!     reads the runtime options specified for MERRA2 data
!   \item[bilinear\_interp\_input](\ref{bilinear_interp_input}) \newline
!    computes the neighbor, weights for bilinear interpolation
!   \item[conserv\_interp\_input](\ref{conserv_interp_input}) \newline
!    computes the neighbor, weights for conservative interpolation
!  \end{description}
!EOP
    real :: gridDesci(LIS_rc%nnest,50)
    integer :: updoy, yr1,mo1,da1,hr1,mn1,ss1
    real :: upgmt
    integer :: n

    allocate(merra2_struc(LIS_rc%nnest))

    do n=1,LIS_rc%nnest
       merra2_struc(n)%ncold = 576
       merra2_struc(n)%nrold = 361
    enddo

    call readcrd_merra2()
    LIS_rc%met_nf(findex) = 14

    merra2_struc%reset_flag = .false.

    do n=1, LIS_rc%nnest
       merra2_struc(n)%ts = 3600  !check
       call LIS_update_timestep(LIS_rc, n, merra2_struc(n)%ts)
    enddo

    gridDesci = 0

    do n=1,LIS_rc%nnest
       gridDesci(n,1) = 0
       gridDesci(n,2) = merra2_struc(n)%ncold
       gridDesci(n,3) = merra2_struc(n)%nrold
       gridDesci(n,4) = -90.000
       gridDesci(n,5) = -180.000
       gridDesci(n,6) = 128
       gridDesci(n,7) = 90.000
       gridDesci(n,8) = 179.375
       gridDesci(n,9) = 0.625
       gridDesci(n,10) = 0.5
       gridDesci(n,20) = 0

       merra2_struc(n)%mi = merra2_struc(n)%ncold*merra2_struc(n)%nrold

       ! Setting up weights for Interpolation
       if(trim(LIS_rc%met_interp(findex)).eq."bilinear") then
          allocate(merra2_struc(n)%n111(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%n121(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%n211(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%n221(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%w111(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%w121(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%w211(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%w221(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          call bilinear_interp_input(n, gridDesci(n,:),&
               merra2_struc(n)%n111,merra2_struc(n)%n121,&
               merra2_struc(n)%n211,merra2_struc(n)%n221,&
               merra2_struc(n)%w111,merra2_struc(n)%w121,&
               merra2_struc(n)%w211,merra2_struc(n)%w221)

       elseif(trim(LIS_rc%met_interp(findex)).eq."budget-bilinear") then
          allocate(merra2_struc(n)%n111(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%n121(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%n211(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%n221(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%w111(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%w121(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%w211(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%w221(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          call bilinear_interp_input(n, gridDesci(n,:),&
               merra2_struc(n)%n111,merra2_struc(n)%n121,&
               merra2_struc(n)%n211,merra2_struc(n)%n221,&
               merra2_struc(n)%w111,merra2_struc(n)%w121,&
               merra2_struc(n)%w211,merra2_struc(n)%w221)

          allocate(merra2_struc(n)%n112(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          allocate(merra2_struc(n)%n122(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          allocate(merra2_struc(n)%n212(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          allocate(merra2_struc(n)%n222(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          allocate(merra2_struc(n)%w112(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          allocate(merra2_struc(n)%w122(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          allocate(merra2_struc(n)%w212(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          allocate(merra2_struc(n)%w222(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          call conserv_interp_input(n, gridDesci(n,:),&
               merra2_struc(n)%n112,merra2_struc(n)%n122,&
               merra2_struc(n)%n212,merra2_struc(n)%n222,&
               merra2_struc(n)%w112,merra2_struc(n)%w122,&
               merra2_struc(n)%w212,merra2_struc(n)%w222)

       elseif(trim(LIS_rc%met_interp(findex)).eq."neighbor") then
          allocate(merra2_struc(n)%n113(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          call neighbor_interp_input(n, gridDesci(n,:),&
               merra2_struc(n)%n113)

       else
          write(LIS_logunit,*) '[ERR] Interpolation option '// &
               trim(LIS_rc%met_interp(findex))//&
               ' for MERRA2 forcing is not supported'
          call LIS_endrun()
       endif

       call merra2_input_box(n)

       call LIS_registerAlarm("MERRA2 forcing alarm",&
            86400.0,86400.0)
       merra2_struc(n)%startFlag = .true.
       merra2_struc(n)%dayFlag = .true.

       merra2_struc(n)%nvars = 14

       ! Forecast mode:
       if(LIS_rc%forecastMode.eq.1) then 
          
          if(mod(LIS_rc%nensem(n),&
               LIS_forecast_struc(1)%niterations).ne.0) then 
             write(LIS_logunit,*) '[ERR] The number of ensembles must be a multiple'
             write(LIS_logunit,*) '[ERR] of the number of iterations '
             write(LIS_logunit,*) '[ERR] nensem = ',LIS_rc%nensem(n)
             write(LIS_logunit,*) '[ERR] niter = ',LIS_forecast_struc(1)%niterations
             call LIS_endrun()
          endif

          allocate(merra2_struc(n)%merraforc1(&
               LIS_forecast_struc(1)%niterations,&
               merra2_struc(n)%nvars, 24, &
               LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%merraforc2(&
               LIS_forecast_struc(1)%niterations,&
               merra2_struc(n)%nvars, 24, &
               LIS_rc%lnc(n)*LIS_rc%lnr(n)))

          merra2_struc(n)%st_iterid = LIS_forecast_struc(1)%st_iterId
          merra2_struc(n)%en_iterId = LIS_forecast_struc(1)%niterations
          merra2_struc(n)%nIter = LIS_forecast_struc(1)%niterations
          
          allocate(merra2_struc(n)%metdata1(LIS_forecast_struc(1)%niterations,&
               LIS_rc%met_nf(findex),&
               LIS_rc%ngrid(n)))
          allocate(merra2_struc(n)%metdata2(LIS_forecast_struc(1)%niterations,&
               LIS_rc%met_nf(findex),&
               LIS_rc%ngrid(n)))
          
       ! Regular retrospective or non-forecast mode:
       else
          allocate(merra2_struc(n)%merraforc1(1,&
               merra2_struc(n)%nvars, 24, &
               LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(merra2_struc(n)%merraforc2(1,&
               merra2_struc(n)%nvars, 24, &
               LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          merra2_struc(n)%st_iterid = 1
          merra2_struc(n)%en_iterId = 1
          merra2_struc(n)%nIter = 1
          
          allocate(merra2_struc(n)%metdata1(1,LIS_rc%met_nf(findex),&
               LIS_rc%ngrid(n)))
          allocate(merra2_struc(n)%metdata2(1,LIS_rc%met_nf(findex),&
               LIS_rc%ngrid(n)))
          
       endif

       merra2_struc(n)%metdata1 = 0
       merra2_struc(n)%metdata2 = 0

       merra2_struc(n)%merraforc1 = LIS_rc%udef
       merra2_struc(n)%merraforc2 = LIS_rc%udef

       if ( LIS_rc%met_ecor(findex) == "lapse-rate" .or. &
            LIS_rc%met_ecor(findex) == "lapse-rate and slope-aspect" .or. &
            LIS_rc%met_ecor(findex) == "micromet" ) then
          call read_merra2_elev(n,findex)
       endif

       ! Set up precipitation climate downscaling:
       if(LIS_rc%pcp_downscale(findex).ne.0) then
          call LIS_init_pcpclimo_native(n,findex,&
               merra2_struc(n)%ncold,&
               merra2_struc(n)%nrold)
       endif
    enddo   ! End nest loop

  end subroutine init_merra2

!BOP
!
! !ROUTINE: merra2_input_box
! \label{merra2_input_box}
!
! !INTERFACE:
  subroutine merra2_input_box(n)
! !USES:
    use LIS_logMod, only : LIS_logunit, LIS_verify
#if (defined SPMD)
    use LIS_mpiMod, only : LIS_mpi_comm, MPI_INTEGER, MPI_MIN, MPI_MAX
#endif
    implicit none
! !ARGUMENTS:
    integer, intent(in) :: n
!
! !DESCRIPTION:
!  Sets merra2\_struc(n)\%c0:c1, r0:r1: the smallest box of the MERRA-2 grid that
!  holds every input point used by the spatial interpolation weights of this
!  process (n111..n221, n112..n222, n113). read\_merra2 then reads only this box
!  instead of the global field, so that each process decompresses only the
!  chunks it needs. Points outside the box are never used by the interpolation.
!  A domain that crosses the date line gets the full width of the grid.
!
!  Also sets merra2\_struc(n)\%cg0:cg1, rg0:rg1, the union of the boxes of all
!  processes: the master process reads this box and broadcasts it, so that the
!  forcing files are read once per run instead of once per process.
!EOP
    integer :: nc, ierr
    integer :: lo(2), hi(2), glo(2), ghi(2)

    nc = merra2_struc(n)%ncold
    merra2_struc(n)%c0 = nc + 1
    merra2_struc(n)%c1 = 0
    merra2_struc(n)%r0 = merra2_struc(n)%nrold + 1
    merra2_struc(n)%r1 = 0

    if(allocated(merra2_struc(n)%n111)) then
       call add_points(merra2_struc(n)%n111)
       call add_points(merra2_struc(n)%n121)
       call add_points(merra2_struc(n)%n211)
       call add_points(merra2_struc(n)%n221)
    endif
    if(allocated(merra2_struc(n)%n112)) then
       call add_points(pack(merra2_struc(n)%n112, .true.))
       call add_points(pack(merra2_struc(n)%n122, .true.))
       call add_points(pack(merra2_struc(n)%n212, .true.))
       call add_points(pack(merra2_struc(n)%n222, .true.))
    endif
    if(allocated(merra2_struc(n)%n113)) then
       call add_points(merra2_struc(n)%n113)
    endif

    ! no input point (should not happen): read the whole grid
    if(merra2_struc(n)%c1 < merra2_struc(n)%c0 .or. &
         merra2_struc(n)%r1 < merra2_struc(n)%r0) then
       merra2_struc(n)%c0 = 1
       merra2_struc(n)%c1 = nc
       merra2_struc(n)%r0 = 1
       merra2_struc(n)%r1 = merra2_struc(n)%nrold
    endif

    lo = (/merra2_struc(n)%c0, merra2_struc(n)%r0/)
    hi = (/merra2_struc(n)%c1, merra2_struc(n)%r1/)
#if (defined SPMD)
    call MPI_Allreduce(lo, glo, 2, MPI_INTEGER, MPI_MIN, LIS_mpi_comm, ierr)
    call LIS_verify(ierr, 'MPI_Allreduce failed in merra2_input_box')
    call MPI_Allreduce(hi, ghi, 2, MPI_INTEGER, MPI_MAX, LIS_mpi_comm, ierr)
    call LIS_verify(ierr, 'MPI_Allreduce failed in merra2_input_box')
#else
    glo = lo
    ghi = hi
#endif
    merra2_struc(n)%cg0 = glo(1)
    merra2_struc(n)%rg0 = glo(2)
    merra2_struc(n)%cg1 = ghi(1)
    merra2_struc(n)%rg1 = ghi(2)

    write(LIS_logunit,*) '[INFO] MERRA2: this process interpolates from grid columns ', &
         merra2_struc(n)%c0,'-',merra2_struc(n)%c1,', rows ', &
         merra2_struc(n)%r0,'-',merra2_struc(n)%r1
    write(LIS_logunit,*) '[INFO] MERRA2: the master process reads grid columns ', &
         merra2_struc(n)%cg0,'-',merra2_struc(n)%cg1,', rows ', &
         merra2_struc(n)%rg0,'-',merra2_struc(n)%rg1, ' and broadcasts them'

  contains

    ! extends the box by the input points k (1-based indices into the
    ! ncold x nrold grid; values <= 0 are unused weights)
    subroutine add_points(k)
      integer, intent(in) :: k(:)
      integer :: i, c, r

      do i = 1, size(k)
         if(k(i) < 1 .or. k(i) > merra2_struc(n)%mi) cycle
         c = mod(k(i)-1, nc) + 1
         r = (k(i)-1)/nc + 1
         merra2_struc(n)%c0 = min(merra2_struc(n)%c0, c)
         merra2_struc(n)%c1 = max(merra2_struc(n)%c1, c)
         merra2_struc(n)%r0 = min(merra2_struc(n)%r0, r)
         merra2_struc(n)%r1 = max(merra2_struc(n)%r1, r)
      enddo
    end subroutine add_points

  end subroutine merra2_input_box
end module merra2_forcingMod

