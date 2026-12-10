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
! !MODULE: LIS_readerMod
!
! !DESCRIPTION:
!  Optional reader process for the meteorological forcing.
!
!  With
!  \begin{verbatim}
!  Forcing reader process:   .true.
!  \end{verbatim}
!  in lis.config, standalone LIS (lisdrv) keeps the last MPI process apart as
!  a reader. It takes no part in the simulation: it reads boxes of variables
!  from netCDF files when the LIS master process asks for them
!  (LIS_reader_get), and sends them back. After a day of forcing has been
!  read, the master asks the reader to read the next day ahead
!  (LIS_reader_prefetch); the reader does that while the other processes
!  compute, so the next day's request is answered from memory.
!
!  The simulation runs on the other processes, with its own communicator
!  (LIS_mpi_comm). It is the same simulation as without the reader on one
!  process less, and gives the same results.
!
!  Only forcing readers that call LIS_reader_get use the reader (MERRA-2,
!  ERA5); reading ahead is done only in normal runs, not in forecast mode
!  (which picks the forcing dates at random);
!  with other forcings it stays idle. The setting is read from lis.config
!  before MPI and ESMF are set up (LIS_reader_init), so it is not read with
!  the other settings in LIS_readConfig. Coupled LIS (NU-WRF) does not use it.
!
! !REVISION HISTORY:
!  10 Dec 2026: first version (sofia_peat), MERRA-2
!  11 Dec 2026: variables of 1 to 3 dimensions, optional variables; ERA5
!EOP
module LIS_readerMod
  use LIS_constantsMod, only : LIS_CONST_PATH_LEN
#if ( defined SPMD )
  use LIS_mpiMod
#endif
#if ( defined USE_NETCDF3 || defined USE_NETCDF4 )
  use netcdf
#endif
  implicit none
  private

  public :: LIS_reader_init      ! all processes, before LIS_config_init
  public :: LIS_reader_serve     ! the reader process: answer requests
  public :: LIS_reader_on        ! is there a reader process?
  public :: LIS_reader_get       ! master: read a box through the reader
  public :: LIS_reader_prefetch  ! master: read the next day ahead
  public :: LIS_reader_stop      ! master: end the reader

  integer, parameter :: VLEN = 64                       ! variable name length
  integer, parameter :: NLEN = LIS_CONST_PATH_LEN + VLEN
  integer, parameter :: OP_READ = 1, OP_PREFETCH = 2, OP_STOP = 3
  integer, parameter :: TAG_REQ = 7101, TAG_NAME = 7102, &
                        TAG_STAT = 7103, TAG_DATA = 7104, TAG_TIME = 7105
  integer, parameter :: MAXREC = 256     ! requests recorded per read (master)
  integer, parameter :: MAXCACHE = 256   ! boxes read ahead (reader)
  integer, parameter :: MAXOPEN = 8      ! files kept open (reader)

  ! one request: variable vname (nd dimensions, 1 to 3) of file fname, box
  ! start st(1:nd), count ct(1:nd); ct(nd+1:3) = 1
  type req_t
     character(len=LIS_CONST_PATH_LEN) :: fname = ''
     character(len=VLEN)               :: vname = ''
     integer                           :: nd = 3
     integer                           :: st(3) = 1, ct(3) = 1
  end type req_t

  logical, save :: reader_on = .false.
  logical, save :: is_master = .false.   ! rank 0: also LIS's master process
  integer, save :: rcomm = -1            ! copy of MPI_COMM_WORLD: master <-> reader
  integer, save :: rrank = -1            ! the reader's rank in rcomm (the last)
  ! the master's requests since the last LIS_reader_prefetch, which repeats
  ! them for the next day
  type(req_t), save :: rec(MAXREC)
  integer, save :: nrec = 0

contains

!BOP
! !ROUTINE: LIS_reader_init
!
! !DESCRIPTION:
!  Called by all processes before LIS_config_init. Without the setting (or
!  without MPI) it does nothing: on = .false., and LIS starts as usual.
!  With it, it starts MPI and splits off the last process as the reader:
!  is_reader is .true. there, and lis_comm is the communicator of the other
!  processes, for LIS_config_init(comm=lis_comm).
!EOP
  subroutine LIS_reader_init(on, is_reader, lis_comm)
    logical, intent(out) :: on, is_reader
    integer, intent(out) :: lis_comm
#if ( defined SPMD )
    logical :: inited
    integer :: ierr, rank, nprocs, color
#endif

    on = .false.
    is_reader = .false.
    lis_comm = -1
#if ( defined SPMD )
    if ( .not. config_flag() ) return
    call MPI_Initialized(inited, ierr)
    if ( .not. inited ) call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierr)
    if ( nprocs < 2 ) then
       write(*,'(a)') '[WARN] Forcing reader process: needs at least 2 MPI '// &
            'processes; running without it'
       return
    endif
    call MPI_Comm_dup(MPI_COMM_WORLD, rcomm, ierr)
    rrank = nprocs - 1
    is_master = ( rank == 0 )
    is_reader = ( rank == rrank )
    color = 0
    if ( is_reader ) color = 1
    ! key = rank: LIS's processes keep their order, so LIS's master is rank 0
    call MPI_Comm_split(MPI_COMM_WORLD, color, rank, lis_comm, ierr)
    ! LIS_endrun aborts all processes, the reader too (aborting only LIS's
    ! communicator left the reader waiting until the time limit)
    LIS_abort_comm = MPI_COMM_WORLD
    reader_on = .true.
    on = .true.
#endif
  end subroutine LIS_reader_init

  ! "Forcing reader process:" in the configuration file (-f/--file, default
  ! lis.config); .false. if missing
  logical function config_flag()
    character(len=*), parameter :: label = 'Forcing reader process:'
    character(len=LIS_CONST_PATH_LEN) :: fname, arg
    character(len=1024) :: line
    integer :: i, nargs, u, ios

    config_flag = .false.
    fname = 'lis.config'
    nargs = command_argument_count()
    i = 1
    do while ( i <= nargs )
       call get_command_argument(i, arg)
       if ( ( trim(arg) == '-f' .or. trim(arg) == '--file' ) .and. i < nargs ) then
          i = i + 1
          call get_command_argument(i, fname)
       endif
       i = i + 1
    enddo
    open(newunit=u, file=trim(fname), status='old', action='read', iostat=ios)
    if ( ios /= 0 ) return   ! LIS reports a missing configuration later
    do
       read(u, '(a)', iostat=ios) line
       if ( ios /= 0 ) exit
       line = adjustl(line)
       if ( line(1:len(label)) == label ) then
          line = adjustl(line(len(label)+1:))
          config_flag = ( line(1:2) == '.t' .or. line(1:2) == '.T' .or. &
                          line(1:1) == 't'  .or. line(1:1) == 'T' )
          exit
       endif
    enddo
    close(u)
  end function config_flag

  logical function LIS_reader_on()
    LIS_reader_on = reader_on
  end function LIS_reader_on

!BOP
! !ROUTINE: LIS_reader_serve
!
! !DESCRIPTION:
!  The reader process: answers the master's requests until it is told to
!  stop, then ends MPI. Boxes read ahead are kept until they are asked for.
!EOP
  subroutine LIS_reader_serve()
#if ( defined SPMD )
    type cache_t
       logical           :: used = .false.
       type(req_t)       :: r
       integer           :: stat = 0
       real, allocatable :: buf(:,:,:)
    end type cache_t
    type(cache_t), allocatable :: cache(:)
    character(len=LIS_CONST_PATH_LEN) :: open_name(MAXOPEN)
    integer :: open_id(MAXOPEN), open_next, next
    integer :: hdr(8), status(MPI_STATUS_SIZE), ierr, k, stat, j
    character(len=NLEN) :: names
    type(req_t) :: r
    real, allocatable :: buf(:,:,:)
    ! timing, reported at the end: reading (incl. opening files), opening only,
    ! reads asked for before they were read ahead (the master waited for those),
    ! and time spent waiting for requests
    double precision :: t_read, t_open, t_demand, t_idle, t0
    integer :: n_ahead, n_demand, n_open

    t_read = 0d0; t_open = 0d0; t_demand = 0d0; t_idle = 0d0
    n_ahead = 0; n_demand = 0; n_open = 0
    allocate(cache(MAXCACHE))
    open_name = ''
    open_id = -1
    open_next = 1
    next = 1
    do
       t0 = MPI_Wtime()
       call MPI_Recv(hdr, 8, MPI_INTEGER, 0, TAG_REQ, rcomm, status, ierr)
       t_idle = t_idle + (MPI_Wtime() - t0)
       if ( hdr(1) == OP_STOP ) exit
       call MPI_Recv(names, NLEN, MPI_CHARACTER, 0, TAG_NAME, rcomm, status, ierr)
       r%fname = names(1:LIS_CONST_PATH_LEN)
       r%vname = names(LIS_CONST_PATH_LEN+1:)
       r%nd = hdr(2)
       r%st = hdr(3:5)
       r%ct = hdr(6:8)
       k = find(r)
       if ( hdr(1) == OP_PREFETCH ) then
          if ( k == 0 ) then
             k = next
             next = mod(next, MAXCACHE) + 1
             cache(k)%used = .true.
             cache(k)%r = r
             if ( allocated(cache(k)%buf) ) deallocate(cache(k)%buf)
             allocate(cache(k)%buf(r%ct(1), r%ct(2), r%ct(3)))
             ! a failure (e.g. a day past the end of the data) is kept, and
             ! the box is read again if it is asked for
             cache(k)%stat = timed_read(r, cache(k)%buf, .true.)
          endif
       else   ! OP_READ
          if ( k > 0 ) then
             if ( cache(k)%stat == 0 ) then
                call move_alloc(cache(k)%buf, buf)
                stat = 0
             endif
             cache(k)%used = .false.
          endif
          if ( .not. allocated(buf) ) then
             allocate(buf(r%ct(1), r%ct(2), r%ct(3)))
             stat = timed_read(r, buf, .false.)
          endif
          call MPI_Send(stat, 1, MPI_INTEGER, 0, TAG_STAT, rcomm, ierr)
          if ( stat == 0 ) &
               call MPI_Send(buf, size(buf), MPI_REAL, 0, TAG_DATA, rcomm, ierr)
          deallocate(buf)
       endif
    enddo
#if ( defined USE_NETCDF3 || defined USE_NETCDF4 )
    do j = 1, MAXOPEN
       if ( open_id(j) /= -1 ) ierr = nf90_close(open_id(j))
    enddo
#endif
    deallocate(cache)
    ! timing to the master, which writes it to its LIS log (LIS_reader_stop)
    call MPI_Send([t_read, t_open, t_demand, t_idle, dble(n_ahead), &
         dble(n_demand), dble(n_open)], 7, MPI_DOUBLE_PRECISION, 0, TAG_TIME, &
         rcomm, ierr)
    call MPI_Finalize(ierr)

  contains

    ! slot of request r among the boxes read ahead; 0 if none
    integer function find(r)
      type(req_t), intent(in) :: r
      integer :: i
      find = 0
      do i = 1, MAXCACHE
         if ( cache(i)%used ) then
            if ( cache(i)%r%fname == r%fname .and. &
                 cache(i)%r%vname == r%vname .and. &
                 all(cache(i)%r%st == r%st) .and. all(cache(i)%r%ct == r%ct) ) then
               find = i
               return
            endif
         endif
      enddo
    end function find

    ! nc_read with timing; ahead: read ahead (else asked for and not yet read)
    integer function timed_read(r, buf, ahead)
      type(req_t), intent(in) :: r
      real, intent(out)       :: buf(:,:,:)
      logical, intent(in)     :: ahead
      double precision :: t
      t = MPI_Wtime()
      timed_read = nc_read(r, buf)
      t = MPI_Wtime() - t
      t_read = t_read + t
      if ( ahead ) then
         n_ahead = n_ahead + 1
      else
         n_demand = n_demand + 1
         t_demand = t_demand + t
      endif
    end function timed_read

    ! reads request r into buf; returns the netCDF status (0: fine)
    integer function nc_read(r, buf)
      type(req_t), intent(in) :: r
      real, intent(out)       :: buf(:,:,:)
#if ( defined USE_NETCDF3 || defined USE_NETCDF4 )
      integer :: i, ncid, varid, ios
      double precision :: t
      ncid = -1
      do i = 1, MAXOPEN
         if ( open_id(i) /= -1 .and. open_name(i) == r%fname ) ncid = open_id(i)
      enddo
      if ( ncid == -1 ) then   ! open it, closing the file opened longest ago
         i = open_next
         open_next = mod(open_next, MAXOPEN) + 1
         if ( open_id(i) /= -1 ) ios = nf90_close(open_id(i))
         open_id(i) = -1
         t = MPI_Wtime()
         nc_read = nf90_open(trim(r%fname), NF90_NOWRITE, ncid)
         t_open = t_open + (MPI_Wtime() - t)
         n_open = n_open + 1
         if ( nc_read /= NF90_NOERR ) return
         open_id(i) = ncid
         open_name(i) = r%fname
      endif
      nc_read = nf90_inq_varid(ncid, trim(r%vname), varid)
      if ( nc_read /= NF90_NOERR ) return
      nc_read = nf90_get_var(ncid, varid, buf, start=r%st(1:r%nd), &
           count=r%ct(1:r%nd))
#else
      nc_read = -1
#endif
    end function nc_read
#endif
  end subroutine LIS_reader_serve

!BOP
! !ROUTINE: LIS_reader_get
!
! !DESCRIPTION:
!  Master process only: variable vname (1 to 3 dimensions) of file fname,
!  box start st, count ct, through the reader process (from memory if it was
!  read ahead). The request is recorded for LIS_reader_prefetch. If the
!  reader could not read it: with ncstat present, ncstat is the netCDF
!  status (e.g. NF90_ENOTVAR for an optional variable) and buf is not set;
!  without it, the run ends.
!EOP
  subroutine LIS_reader_get(fname, vname, st, ct, buf, ncstat)
    use LIS_logMod, only : LIS_logunit, LIS_endrun
    character(len=*), intent(in)   :: fname, vname
    integer, intent(in)            :: st(:), ct(:)
    real, intent(out)              :: buf(*)
    integer, intent(out), optional :: ncstat
#if ( defined SPMD )
    type(req_t) :: r
    integer :: stat, ierr, status(MPI_STATUS_SIZE)

    r = make_req(fname, vname, st, ct)
    call send_req(OP_READ, r)
    if ( nrec < MAXREC ) then
       nrec = nrec + 1
       rec(nrec) = r
    endif
    call MPI_Recv(stat, 1, MPI_INTEGER, rrank, TAG_STAT, rcomm, status, ierr)
    if ( present(ncstat) ) ncstat = stat
    if ( stat /= 0 .and. present(ncstat) ) return
    if ( stat /= 0 ) then
#if ( defined USE_NETCDF3 || defined USE_NETCDF4 )
       write(LIS_logunit,*) '[ERR] forcing reader process: reading ', &
            trim(vname), ' from ', trim(fname), ' failed: ', &
            trim(nf90_strerror(stat))
#endif
       call LIS_endrun()
    endif
    call MPI_Recv(buf, product(r%ct), MPI_REAL, rrank, TAG_DATA, rcomm, &
         status, ierr)
#endif
  end subroutine LIS_reader_get

!BOP
! !ROUTINE: LIS_reader_prefetch
!
! !DESCRIPTION:
!  Master process only, after a day has been read: asks the reader to read
!  the same variables and boxes again, from the files newnames(i) instead of
!  oldnames(i) (e.g. the next day's files). Requests from other files are
!  not repeated. Starts a new recording.
!EOP
  subroutine LIS_reader_prefetch(oldnames, newnames)
    character(len=*), intent(in) :: oldnames(:), newnames(:)
    type(req_t) :: r
    integer :: i, j

    if ( .not. reader_on .or. .not. is_master ) return
    do i = 1, nrec
       do j = 1, size(oldnames)
          if ( len_trim(oldnames(j)) > 0 .and. &
               trim(rec(i)%fname) == trim(oldnames(j)) ) then
             r = rec(i)
             r%fname = newnames(j)
             call send_req(OP_PREFETCH, r)
             exit
          endif
       enddo
    enddo
    nrec = 0
  end subroutine LIS_reader_prefetch

  ! master process only: ends the reader (before LIS ends MPI)
  subroutine LIS_reader_stop()
    use LIS_logMod, only : LIS_logunit
    type(req_t) :: r
#if ( defined SPMD )
    double precision :: t(7)
    integer :: status(MPI_STATUS_SIZE), ierr
#endif
    if ( .not. reader_on .or. .not. is_master ) return
    call send_req(OP_STOP, r)
#if ( defined SPMD )
    ! the reader's timing: reading (incl. opening files), opening only, reads
    ! asked for before they were read ahead (the master waited for those),
    ! and time the reader waited for requests
    call MPI_Recv(t, 7, MPI_DOUBLE_PRECISION, rrank, TAG_TIME, rcomm, status, ierr)
    write(LIS_logunit,'(a,i0,a,i0,a,i0,a,i0,a)') &
         '[INFO] forcing reader process: ', nint(t(5)+t(6)), ' boxes read (', &
         nint(t(5)), ' ahead, ', nint(t(6)), ' on demand), ', nint(t(7)), &
         ' files opened'
    write(LIS_logunit,'(a,f0.2,a,f0.2,a,f0.2,a,f0.2,a)') &
         '[INFO] forcing reader process: read time ', t(1), ' s (opening ', &
         t(2), ' s, on demand ', t(3), ' s), waiting for requests ', t(4), ' s'
#endif
  end subroutine LIS_reader_stop

  type(req_t) function make_req(fname, vname, st, ct) result(r)
    character(len=*), intent(in) :: fname, vname
    integer, intent(in)          :: st(:), ct(:)
    r%fname = fname
    r%vname = vname
    r%nd = size(st)
    r%st = 1
    r%ct = 1
    r%st(1:r%nd) = st
    r%ct(1:r%nd) = ct
  end function make_req

  subroutine send_req(op, r)
    integer, intent(in)     :: op
    type(req_t), intent(in) :: r
#if ( defined SPMD )
    integer :: hdr(8), ierr
    character(len=NLEN) :: names

    hdr(1) = op
    hdr(2) = r%nd
    hdr(3:5) = r%st
    hdr(6:8) = r%ct
    call MPI_Send(hdr, 8, MPI_INTEGER, rrank, TAG_REQ, rcomm, ierr)
    if ( op /= OP_STOP ) then
       names = ''
       names(1:LIS_CONST_PATH_LEN) = r%fname
       names(LIS_CONST_PATH_LEN+1:) = r%vname
       call MPI_Send(names, NLEN, MPI_CHARACTER, rrank, TAG_NAME, rcomm, ierr)
    endif
#endif
  end subroutine send_req

end module LIS_readerMod
