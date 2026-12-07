!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
#include "LIS_misc.h"
module era5_forcingMod
!BOP
! !MODULE: era5_forcingMod
!
! !DESCRIPTION:
!  This module contains variables and data structures that are used
!  for the implementation of the ERA5 forcing data.
!  The data is global 1 degree dataset in latlon
!  projection, and at 1 hourly intervals. The derived
!  data type {\tt era5\_struc}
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
!  \item[era5time1]
!    The nearest, previous 1 hour instance of the incoming
!    data (as a real time).
!  \item[era5time2]
!    The nearest, next 1 hour instance of the incoming
!    data (as a real time).
!  \item[era5dir]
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
  public :: init_era5      !defines the native resolution of
                             !the input data
!-----------------------------------------------------------------------------
! !PUBLIC TYPES:
!-----------------------------------------------------------------------------
  public :: era5_struc

!EOP
  type, public ::  era5_type_dec

     integer      :: npts
     real         :: ts
     integer      :: ncold, nrold
     character(len=LIS_CONST_PATH_LEN) :: era5dir   !ERA5 Forcing Directory
     character(len=LIS_CONST_PATH_LEN) :: mapfile
     real*8       :: era5time1,era5time2
     logical      :: reset_flag
     integer      :: mo1,mo2

     integer, allocatable :: G2P(:,:)
     ! Part of the grid that the interpolation of this process uses (see
     ! era5_input_box): columns c0:c1, rows r0:r1
     integer                :: c0, c1, r0, r1
     ! Union of the boxes of all processes (columns cg0:cg1, rows rg0:rg1) and
     ! its nbox land points: the master process reads land points pg0:pg1 of the
     ! forcing files, keeps the nbox points of the union box (boxpts: their
     ! indices into the npts land points) and broadcasts them; G2B maps a grid
     ! cell of the union box to its index 1..nbox (0: sea). See era5_input_box.
     integer                :: cg0, cg1, rg0, rg1
     integer                :: nbox, pg0, pg1
     integer, allocatable   :: boxpts(:)
     integer, allocatable   :: G2B(:,:)
     integer                :: mi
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

     real, allocatable      :: tair1(:,:)
     real, allocatable      :: qair1(:,:)
     real, allocatable      :: wind1(:,:)
     real, allocatable      :: ps1(:,:)
     real, allocatable      :: rainf1(:,:)
     real, allocatable      :: snowf1(:,:)
     real, allocatable      :: dirswd1(:,:)
     real, allocatable      :: difswd1(:,:)
     real, allocatable      :: swd1(:,:)
     real, allocatable      :: lwd1(:,:)

     real, allocatable      :: tair2(:,:)
     real, allocatable      :: qair2(:,:)
     real, allocatable      :: wind2(:,:)
     real, allocatable      :: ps2(:,:)
     real, allocatable      :: rainf2(:,:)
     real, allocatable      :: snowf2(:,:)
     real, allocatable      :: dirswd2(:,:)
     real, allocatable      :: difswd2(:,:)
     real, allocatable      :: swd2(:,:)
     real, allocatable      :: lwd2(:,:)

     integer            :: nvars
     integer            :: uselml

     real*8             :: ringtime
     
     integer            :: nIter, st_iterid,en_iterid

     real, allocatable :: metdata1(:,:,:) 
     real, allocatable :: metdata2(:,:,:) 

  end type era5_type_dec

  type(era5_type_dec), allocatable :: era5_struc(:)

contains

!BOP
!
! !ROUTINE: init_era5
! \label{init_era5}
!
! !REVISION HISTORY:
! 23 Dec 2019: Sujay Kumar, initial code 
!
! !INTERFACE:
  subroutine init_era5(findex)

! !USES:
    use LIS_coreMod
    use LIS_timeMgrMod
    use LIS_logMod
    use LIS_spatialDownscalingMod, only : LIS_init_pcpclimo_native
    use LIS_forecastMod
#if(defined USE_NETCDF3 || defined USE_NETCDF4)      
  use netcdf
#endif

    implicit none
! !AGRUMENTS:
    integer, intent(in) :: findex
!
! !DESCRIPTION:
!  Defines the native resolution of the input forcing for ERA5
!  data. The grid description arrays are based on the decoding
!  schemes used by NCEP and followed in the LIS interpolation
!  schemes (see Section~\ref{interp}).
!
!  The routines invoked are:
!  \begin{description}
!   \item[readcrd\_era5](\ref{readcrd_era5}) \newline
!     reads the runtime options specified for ERA5 data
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
    integer :: ftn
    integer :: G2Pid


    allocate(era5_struc(LIS_rc%nnest))

    do n=1,LIS_rc%nnest
       
       era5_struc(n)%ncold = 1440
       era5_struc(n)%nrold = 720
       era5_struc(n)%npts = 340819
       era5_struc(n)%mo1 = -1
       era5_struc(n)%mo2 = -1

         
       allocate(era5_struc(n)%tair1(LIS_rc%lnc(n)*LIS_rc%lnr(n),745))
       allocate(era5_struc(n)%qair1(LIS_rc%lnc(n)*LIS_rc%lnr(n),745))
       allocate(era5_struc(n)%wind1(LIS_rc%lnc(n)*LIS_rc%lnr(n),745))
       allocate(era5_struc(n)%ps1(LIS_rc%lnc(n)*LIS_rc%lnr(n),745))
       allocate(era5_struc(n)%rainf1(LIS_rc%lnc(n)*LIS_rc%lnr(n),745))
       allocate(era5_struc(n)%swd1(LIS_rc%lnc(n)*LIS_rc%lnr(n),745))
       allocate(era5_struc(n)%lwd1(LIS_rc%lnc(n)*LIS_rc%lnr(n),745))

       allocate(era5_struc(n)%tair2(LIS_rc%lnc(n)*LIS_rc%lnr(n),745))
       allocate(era5_struc(n)%qair2(LIS_rc%lnc(n)*LIS_rc%lnr(n),745))
       allocate(era5_struc(n)%wind2(LIS_rc%lnc(n)*LIS_rc%lnr(n),745))
       allocate(era5_struc(n)%ps2(LIS_rc%lnc(n)*LIS_rc%lnr(n),745))
       allocate(era5_struc(n)%rainf2(LIS_rc%lnc(n)*LIS_rc%lnr(n),745))
       allocate(era5_struc(n)%swd2(LIS_rc%lnc(n)*LIS_rc%lnr(n),745))
       allocate(era5_struc(n)%lwd2(LIS_rc%lnc(n)*LIS_rc%lnr(n),745))

    enddo

    call readcrd_era5()
    LIS_rc%met_nf(findex) = 8

    era5_struc%reset_flag = .false.

    do n=1, LIS_rc%nnest
       era5_struc(n)%ts = 3600  !check
       call LIS_update_timestep(LIS_rc, n, era5_struc(n)%ts)
    enddo

    gridDesci = 0

    do n=1,LIS_rc%nnest
       gridDesci(n,1) = 0
       gridDesci(n,2) = era5_struc(n)%ncold
       gridDesci(n,3) = era5_struc(n)%nrold
       gridDesci(n,4) = -89.875
       gridDesci(n,5) = -179.875
       gridDesci(n,6) = 128
       gridDesci(n,7) = 89.875
       gridDesci(n,8) = 179.875
       gridDesci(n,9) = 0.25
       gridDesci(n,10) = 0.25
       gridDesci(n,20) = 0

       era5_struc(n)%mi = era5_struc(n)%ncold*era5_struc(n)%nrold

       ! Setting up weights for Interpolation
       if(trim(LIS_rc%met_interp(findex)).eq."bilinear") then
          allocate(era5_struc(n)%n111(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(era5_struc(n)%n121(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(era5_struc(n)%n211(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(era5_struc(n)%n221(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(era5_struc(n)%w111(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(era5_struc(n)%w121(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(era5_struc(n)%w211(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(era5_struc(n)%w221(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          call bilinear_interp_input(n, gridDesci(n,:),&
               era5_struc(n)%n111,era5_struc(n)%n121,&
               era5_struc(n)%n211,era5_struc(n)%n221,&
               era5_struc(n)%w111,era5_struc(n)%w121,&
               era5_struc(n)%w211,era5_struc(n)%w221)

       elseif(trim(LIS_rc%met_interp(findex)).eq."budget-bilinear") then
          allocate(era5_struc(n)%n111(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(era5_struc(n)%n121(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(era5_struc(n)%n211(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(era5_struc(n)%n221(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(era5_struc(n)%w111(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(era5_struc(n)%w121(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(era5_struc(n)%w211(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          allocate(era5_struc(n)%w221(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          call bilinear_interp_input(n, gridDesci(n,:),&
               era5_struc(n)%n111,era5_struc(n)%n121,&
               era5_struc(n)%n211,era5_struc(n)%n221,&
               era5_struc(n)%w111,era5_struc(n)%w121,&
               era5_struc(n)%w211,era5_struc(n)%w221)

          allocate(era5_struc(n)%n112(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          allocate(era5_struc(n)%n122(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          allocate(era5_struc(n)%n212(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          allocate(era5_struc(n)%n222(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          allocate(era5_struc(n)%w112(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          allocate(era5_struc(n)%w122(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          allocate(era5_struc(n)%w212(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          allocate(era5_struc(n)%w222(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
          call conserv_interp_input(n, gridDesci(n,:),&
               era5_struc(n)%n112,era5_struc(n)%n122,&
               era5_struc(n)%n212,era5_struc(n)%n222,&
               era5_struc(n)%w112,era5_struc(n)%w122,&
               era5_struc(n)%w212,era5_struc(n)%w222)

       elseif(trim(LIS_rc%met_interp(findex)).eq."neighbor") then
          allocate(era5_struc(n)%n113(LIS_rc%lnc(n)*LIS_rc%lnr(n)))
          call neighbor_interp_input(n, gridDesci(n,:),&
               era5_struc(n)%n113)

       else
          write(LIS_logunit,*) '[ERR] Interpolation option '// &
               trim(LIS_rc%met_interp(findex))//&
               ' for ERA5 forcing is not supported'
          call LIS_endrun()
       endif

       call LIS_registerAlarm("ERA5 forcing alarm",&
            86400.0,86400.0)
       era5_struc(n)%startFlag = .true.
       era5_struc(n)%dayFlag = .true.

       era5_struc(n)%nvars = 8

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

          era5_struc(n)%st_iterid = LIS_forecast_struc(1)%st_iterId
          era5_struc(n)%en_iterId = LIS_forecast_struc(1)%niterations
          era5_struc(n)%nIter = LIS_forecast_struc(1)%niterations
          
          allocate(era5_struc(n)%metdata1(LIS_forecast_struc(1)%niterations,&
               LIS_rc%met_nf(findex),&
               LIS_rc%ngrid(n)))
          allocate(era5_struc(n)%metdata2(LIS_forecast_struc(1)%niterations,&
               LIS_rc%met_nf(findex),&
               LIS_rc%ngrid(n)))
          
       ! Regular retrospective or non-forecast mode:
       else

          era5_struc(n)%st_iterid = 1
          era5_struc(n)%en_iterId = 1
          era5_struc(n)%nIter = 1
          
          allocate(era5_struc(n)%metdata1(1,LIS_rc%met_nf(findex),&
               LIS_rc%ngrid(n)))
          allocate(era5_struc(n)%metdata2(1,LIS_rc%met_nf(findex),&
               LIS_rc%ngrid(n)))
          
       endif

       era5_struc(n)%metdata1 = 0
       era5_struc(n)%metdata2 = 0



       ! Set up precipitation climate downscaling:
       if(LIS_rc%pcp_downscale(findex).ne.0) then
          call LIS_init_pcpclimo_native(n,findex,&
               era5_struc(n)%ncold,&
               era5_struc(n)%nrold)
       endif

#if(defined USE_NETCDF3 || defined USE_NETCDF4) 

       allocate(era5_struc(n)%G2P(era5_struc(n)%ncold,&
               era5_struc(n)%nrold))
       
       call LIS_verify(nf90_open(path=trim(era5_struc(n)%mapfile), &
            mode=NF90_NOWRITE, &
          ncid=ftn), 'nf90_open failed for '//trim(era5_struc(n)%mapfile))

       call LIS_verify(nf90_inq_varid(ftn,'G2P',G2PId), &
            'nf90_inq_varid failed for G2P in read_era5')

       call LIS_verify(nf90_get_var(ftn,G2PId, era5_struc(n)%G2P),&
            'nf90_get_var failed for G2P in read_era5') 
       call LIS_verify(nf90_close(ftn))

       call era5_input_box(n)
#endif
       
       if ( LIS_rc%met_ecor(findex) == "lapse-rate" .or. &
            LIS_rc%met_ecor(findex) == "lapse-rate and slope-aspect" ) then

          call read_era5_elev(n,findex)
       endif

    enddo   ! End nest loop
    
    
  end subroutine init_era5

!BOP
!
! !ROUTINE: era5_input_box
! \label{era5_input_box}
!
! !INTERFACE:
  subroutine era5_input_box(n)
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
!  Sets era5\_struc(n)\%c0:c1, r0:r1: the smallest box of the ERA5 grid that
!  holds every input point used by the spatial interpolation weights of this
!  process (n111..n221, n112..n222, n113); interp\_era5\_var fills only this
!  box. Points outside the box are never used by the interpolation. A domain
!  that crosses the date line gets the full width of the grid.
!
!  Also sets the union of the boxes of all processes (cg0:cg1, rg0:rg1), its
!  land points (nbox, boxpts, G2B; the npts points stored in the forcing files
!  are mapped to the grid by G2P) and the range pg0:pg1 of land points that
!  holds them: the master process reads this range, keeps the land points of
!  the union box and broadcasts them (read\_era5), so that the forcing files are
!  read once per run instead of once per process.
!EOP
    integer :: nc, c, r, k, ierr
    integer :: lo(2), hi(2), glo(2), ghi(2)

    nc = era5_struc(n)%ncold
    era5_struc(n)%c0 = nc + 1
    era5_struc(n)%c1 = 0
    era5_struc(n)%r0 = era5_struc(n)%nrold + 1
    era5_struc(n)%r1 = 0

    if(allocated(era5_struc(n)%n111)) then
       call add_points(era5_struc(n)%n111)
       call add_points(era5_struc(n)%n121)
       call add_points(era5_struc(n)%n211)
       call add_points(era5_struc(n)%n221)
    endif
    if(allocated(era5_struc(n)%n112)) then
       call add_points(pack(era5_struc(n)%n112, .true.))
       call add_points(pack(era5_struc(n)%n122, .true.))
       call add_points(pack(era5_struc(n)%n212, .true.))
       call add_points(pack(era5_struc(n)%n222, .true.))
    endif
    if(allocated(era5_struc(n)%n113)) then
       call add_points(era5_struc(n)%n113)
    endif

    ! no input point (should not happen): the whole grid
    if(era5_struc(n)%c1 < era5_struc(n)%c0 .or. &
         era5_struc(n)%r1 < era5_struc(n)%r0) then
       era5_struc(n)%c0 = 1
       era5_struc(n)%c1 = nc
       era5_struc(n)%r0 = 1
       era5_struc(n)%r1 = era5_struc(n)%nrold
    endif

    ! union of the boxes of all processes
    lo = (/era5_struc(n)%c0, era5_struc(n)%r0/)
    hi = (/era5_struc(n)%c1, era5_struc(n)%r1/)
#if (defined SPMD)
    call MPI_Allreduce(lo, glo, 2, MPI_INTEGER, MPI_MIN, LIS_mpi_comm, ierr)
    call LIS_verify(ierr, 'MPI_Allreduce failed in era5_input_box')
    call MPI_Allreduce(hi, ghi, 2, MPI_INTEGER, MPI_MAX, LIS_mpi_comm, ierr)
    call LIS_verify(ierr, 'MPI_Allreduce failed in era5_input_box')
#else
    glo = lo
    ghi = hi
#endif
    era5_struc(n)%cg0 = glo(1)
    era5_struc(n)%rg0 = glo(2)
    era5_struc(n)%cg1 = ghi(1)
    era5_struc(n)%rg1 = ghi(2)

    ! land points of the union box (G2P > 0: index of the land point in the
    ! files, else sea), numbered 1..nbox (row by row)
    allocate(era5_struc(n)%G2B(era5_struc(n)%cg0:era5_struc(n)%cg1, &
         era5_struc(n)%rg0:era5_struc(n)%rg1))
    era5_struc(n)%nbox = count(era5_struc(n)%G2P( &
         era5_struc(n)%cg0:era5_struc(n)%cg1, &
         era5_struc(n)%rg0:era5_struc(n)%rg1) > 0)
    allocate(era5_struc(n)%boxpts(max(era5_struc(n)%nbox, 1)))
    era5_struc(n)%boxpts = 1
    era5_struc(n)%G2B = 0
    k = 0
    do r = era5_struc(n)%rg0, era5_struc(n)%rg1
       do c = era5_struc(n)%cg0, era5_struc(n)%cg1
          if(era5_struc(n)%G2P(c,r) > 0) then
             k = k + 1
             era5_struc(n)%G2B(c,r) = k
             era5_struc(n)%boxpts(k) = era5_struc(n)%G2P(c,r)
          endif
       enddo
    enddo
    ! the range of land points the master reads (one point if there is no land)
    era5_struc(n)%pg0 = minval(era5_struc(n)%boxpts)
    era5_struc(n)%pg1 = maxval(era5_struc(n)%boxpts)

    write(LIS_logunit,*) '[INFO] ERA5: this process interpolates from grid columns ', &
         era5_struc(n)%c0,'-',era5_struc(n)%c1,', rows ', &
         era5_struc(n)%r0,'-',era5_struc(n)%r1
    write(LIS_logunit,*) '[INFO] ERA5: the master process reads land points ', &
         era5_struc(n)%pg0,'-',era5_struc(n)%pg1,' of ',era5_struc(n)%npts, &
         ' and broadcasts the ',era5_struc(n)%nbox,' in grid columns ', &
         era5_struc(n)%cg0,'-',era5_struc(n)%cg1,', rows ', &
         era5_struc(n)%rg0,'-',era5_struc(n)%rg1

  contains

    ! extends the box by the input points k (1-based indices into the
    ! ncold x nrold grid; values <= 0 are unused weights)
    subroutine add_points(k)
      integer, intent(in) :: k(:)
      integer :: i, c, r

      do i = 1, size(k)
         if(k(i) < 1 .or. k(i) > era5_struc(n)%mi) cycle
         c = mod(k(i)-1, nc) + 1
         r = (k(i)-1)/nc + 1
         era5_struc(n)%c0 = min(era5_struc(n)%c0, c)
         era5_struc(n)%c1 = max(era5_struc(n)%c1, c)
         era5_struc(n)%r0 = min(era5_struc(n)%r0, r)
         era5_struc(n)%r1 = max(era5_struc(n)%r1, r)
      enddo
    end subroutine add_points

  end subroutine era5_input_box
end module era5_forcingMod

