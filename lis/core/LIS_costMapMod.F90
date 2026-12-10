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
!BOP
!
! !MODULE: LIS_costMapMod
!
! !DESCRIPTION:
!  Measures the computing cost of the surface models per grid cell, for the
!  decomposition by processes (see decompose_npes in LIS_domainMod).
!
!  With "Decomposition cost map output file:" set, the surface models time
!  the work of each of their tiles. At the end of the run, LIS_costmap_write
!  adds the times up per grid cell, over all surface model types and all
!  processes, and writes them (variable COST, seconds, east_west x
!  north_south) to that file.
!
!  A later run reads the file with "Decomposition cost map file:" and gives
!  each process about the same cost instead of about the same number of land
!  cells. A missing or unusable map only gives a warning (the processes then
!  get the same number of land cells), since the map never changes the
!  results. The map is written as a new file: an existing file or link of
!  that name is removed first, so a map linked into the run directory is
!  not overwritten. So input and output can be the same file: in a chain of runs
!  (one restart to the next), the first run writes it and each later run
!  reads the map of the run before, so the decomposition follows changes in
!  the cost.
!
!  Timing a surface model: in its tile loop,
!
!     do_costmap = LIS_costmap_on()
!     do t = 1, LIS_rc%npatch(n, LIS_rc%lsm_index)
!        if ( do_costmap ) call LIS_costmap_lap(n, LIS_rc%lsm_index, t)
!        ...
!     enddo
!     if ( do_costmap ) call LIS_costmap_lap(n, LIS_rc%lsm_index, 0)
!
!  Each lap gives the time since the previous lap to the tile of the previous
!  lap; tile 0 ends the timing. This needs no call at the end of the loop
!  body, so "cycle" in the loop does not matter. Only the time spent inside
!  the timed loops counts; a lap costs a fraction of a microsecond.
!
!  Surface models with a tile loop are timed (Noah, Noah-MP, CLM2, VIC, ...,
!  Crocus, FLake, the Noah-MP glacier model); models that compute all tiles in
!  one call (JULES, Catchment, SUMMA, SnowModel) are not, and their cost is
!  missing from the map.
!
! !REVISION HISTORY:
!  2026-12: first version
!
!EOP
module LIS_costMapMod
  implicit none
  private

  public :: LIS_costmap_on
  public :: LIS_costmap_lap
  public :: LIS_costmap_write

  type costmap_cost
     real(8), allocatable :: cost(:)   ! seconds per local tile
  end type costmap_cost
  type(costmap_cost), allocatable :: cm(:,:)   ! (nest, surface model type)

  ! the running lap
  integer :: lap_n = 0, lap_m = 0, lap_t = 0
  real(8) :: lap_start = 0.0d0

contains

!BOP
! !ROUTINE: LIS_costmap_on
! !DESCRIPTION: whether the cost is measured ("Decomposition cost map output
!  file:" set)
!EOP
  logical function LIS_costmap_on()
    use LIS_coreMod, only : LIS_rc
    LIS_costmap_on = trim(LIS_rc%decomp_costmap_out) /= "none"
  end function LIS_costmap_on

  real(8) function clock()
#if (defined SPMD)
    use LIS_mpiMod, only : MPI_Wtime
    clock = MPI_Wtime()
#else
    integer(8) :: count, rate
    call system_clock(count, rate)
    clock = real(count, 8) / real(rate, 8)
#endif
  end function clock

!BOP
! !ROUTINE: LIS_costmap_lap
! !DESCRIPTION: gives the time since the previous lap to the tile of the
!  previous lap, and starts timing tile t of surface model type m (e.g.
!  LIS_rc%lsm_index) of nest n; t = 0 only ends the previous lap.
!EOP
  subroutine LIS_costmap_lap(n, m, t)
    integer, intent(in) :: n, m, t
    real(8) :: now

    now = clock()
    if ( lap_t > 0 ) then
       call costmap_alloc(lap_n, lap_m)
       cm(lap_n, lap_m)%cost(lap_t) = cm(lap_n, lap_m)%cost(lap_t) + &
            (now - lap_start)
    endif
    lap_n = n
    lap_m = m
    lap_t = t
    lap_start = now
  end subroutine LIS_costmap_lap

  subroutine costmap_alloc(n, m)
    use LIS_coreMod, only : LIS_rc
    integer, intent(in) :: n, m
    if ( .not. allocated(cm) ) &
         allocate(cm(LIS_rc%nnest, LIS_rc%max_model_types))
    if ( .not. allocated(cm(n, m)%cost) ) then
       allocate(cm(n, m)%cost(LIS_rc%npatch(n, m)))
       cm(n, m)%cost = 0.0d0
    endif
  end subroutine costmap_alloc

!BOP
! !ROUTINE: LIS_costmap_write
! !DESCRIPTION: adds the tile costs up per grid cell over all surface model
!  types and all processes and writes the map (nest 1) on the master
!  process. Must be called by all processes.
!EOP
  subroutine LIS_costmap_write()
    use, intrinsic :: iso_c_binding, only : c_char, c_int, c_null_char
    use LIS_coreMod, only : LIS_rc, LIS_surface, LIS_localPet, LIS_npes, &
         LIS_masterproc, LIS_ews_halo_ind, LIS_nss_halo_ind
    use LIS_logMod,  only : LIS_logunit, LIS_verify
#if (defined SPMD)
    use LIS_mpiMod
#endif
#if ( defined USE_NETCDF3 || defined USE_NETCDF4 )
    use netcdf
#endif
    integer, parameter :: n = 1
    integer :: nt, m, t, i, k, gnc, gnr, col, row, ierr, total
    integer :: ftn, dimids(2), costid
    integer(c_int) :: rc_unlink
    interface
       ! C library: removes a file or a link (not the file a link points to)
       integer(c_int) function c_unlink(path) bind(C, name='unlink')
         import :: c_char, c_int
         character(kind=c_char), dimension(*) :: path
       end function c_unlink
    end interface
    integer, allocatable :: gidx(:), all_gidx(:), counts(:), displs(:)
    real(8), allocatable :: cost(:), all_cost(:), gcost(:)

    if ( .not. LIS_costmap_on() ) return
    call LIS_costmap_lap(0, 0, 0)   ! end a lap left running
    if ( LIS_rc%nnest > 1 ) then
       write(LIS_logunit,*) '[WARN] cost map: only nest 1 is written'
    endif
    gnc = LIS_rc%gnc(n)
    gnr = LIS_rc%gnr(n)

    ! the timed tiles of all surface model types: global cell index and cost
    nt = 0
    do m = 1, LIS_rc%max_model_types
       if ( allocated(cm) ) then
          if ( allocated(cm(n, m)%cost) ) nt = nt + size(cm(n, m)%cost)
       endif
    enddo
    allocate(gidx(nt), cost(nt))
    k = 0
    do m = 1, LIS_rc%max_model_types
       if ( .not. allocated(cm) ) exit
       if ( .not. allocated(cm(n, m)%cost) ) cycle
       do t = 1, size(cm(n, m)%cost)
          k = k + 1
          col = LIS_ews_halo_ind(n, LIS_localPet+1) - 1 + &
               LIS_surface(n, m)%tile(t)%col
          row = LIS_nss_halo_ind(n, LIS_localPet+1) - 1 + &
               LIS_surface(n, m)%tile(t)%row
          gidx(k) = col + (row - 1) * gnc
          cost(k) = cm(n, m)%cost(t)
       enddo
    enddo

    allocate(counts(LIS_npes), displs(LIS_npes))
#if (defined SPMD)
    call MPI_Gather(nt, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, 0, &
         LIS_mpi_comm, ierr)
#else
    counts(1) = nt
#endif
    displs(1) = 0
    do i = 2, LIS_npes
       displs(i) = displs(i-1) + counts(i-1)
    enddo
    total = sum(counts)
    if ( LIS_masterproc ) then
       allocate(all_gidx(max(total, 1)), all_cost(max(total, 1)))
    else
       allocate(all_gidx(1), all_cost(1))
    endif
#if (defined SPMD)
    call MPI_Gatherv(gidx, nt, MPI_INTEGER, all_gidx, counts, displs, &
         MPI_INTEGER, 0, LIS_mpi_comm, ierr)
    call MPI_Gatherv(cost, nt, MPI_DOUBLE_PRECISION, all_cost, &
         counts, displs, MPI_DOUBLE_PRECISION, 0, LIS_mpi_comm, ierr)
#else
    all_gidx(1:nt) = gidx
    all_cost(1:nt) = cost
#endif

    if ( LIS_masterproc ) then
       allocate(gcost(gnc*gnr))
       gcost = 0.0d0
       do i = 1, total
          gcost(all_gidx(i)) = gcost(all_gidx(i)) + all_cost(i)
       enddo
       ! Remove the file first: if it is a link (e.g. to the map this run read,
       ! linked into the run directory), netCDF would write through the link
       ! and overwrite the file it points to. Removing a link removes only the
       ! link; a missing file is fine.
       rc_unlink = c_unlink(trim(LIS_rc%decomp_costmap_out)//c_null_char)
#if ( defined USE_NETCDF3 || defined USE_NETCDF4 )
       call LIS_verify(nf90_create(trim(LIS_rc%decomp_costmap_out), &
            NF90_CLOBBER, ftn), 'cost map: nf90_create failed for '// &
            trim(LIS_rc%decomp_costmap_out))
       call LIS_verify(nf90_def_dim(ftn, 'east_west', gnc, dimids(1)), &
            'cost map: nf90_def_dim failed')
       call LIS_verify(nf90_def_dim(ftn, 'north_south', gnr, dimids(2)), &
            'cost map: nf90_def_dim failed')
       call LIS_verify(nf90_def_var(ftn, 'COST', NF90_DOUBLE, dimids, &
            costid), 'cost map: nf90_def_var failed')
       call LIS_verify(nf90_put_att(ftn, costid, 'units', 's'), &
            'cost map: nf90_put_att failed')
       call LIS_verify(nf90_put_att(ftn, costid, 'long_name', &
            'surface model computing time per grid cell, summed '// &
            'over its tiles'), 'cost map: nf90_put_att failed')
       call LIS_verify(nf90_put_att(ftn, NF90_GLOBAL, 'processes', &
            LIS_npes), 'cost map: nf90_put_att failed')
       call LIS_verify(nf90_enddef(ftn), 'cost map: nf90_enddef failed')
       call LIS_verify(nf90_put_var(ftn, costid, &
            reshape(gcost, (/gnc, gnr/))), 'cost map: nf90_put_var failed')
       call LIS_verify(nf90_close(ftn), 'cost map: nf90_close failed')
#endif
       write(LIS_logunit,'(a,a,a,es10.3,a)') ' [INFO] cost map written: ', &
            trim(LIS_rc%decomp_costmap_out), ', total ', sum(gcost), ' s'
       deallocate(gcost)
    endif
    deallocate(gidx, cost, counts, displs, all_gidx, all_cost)
  end subroutine LIS_costmap_write

end module LIS_costMapMod
