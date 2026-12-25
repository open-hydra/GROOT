!! ============================================================
!! The outputs of GROOT replace the previous files only when complete ([GROOT-IO] atomic-output).
!!
!! On a domain of one block built in memory (as vtk_io builds it), GROOT_postprocess writes OUTPUT/rad-field and
!! OUTPUT/rad-wall, in tecplot ascii and in vtk ascii:
!!
!!   1. atomic-output = true: the files are written.
!!   2. The temporary names of both files (rad-field.part.tec, rad-wall.part.tec; .part.vtm) are directories, so that
!!      the writes fail, and the domain holds other values: GROOT_postprocess returns, and the files of 1 stay, byte for
!!      byte (run.sh checks the two warnings in the log).
!!   3. atomic-output = false, the directories still there: the files are written in place, the new values.
!!   4. The directories removed, atomic-output = true again: the same bytes as 3 (the content does not depend on the key).
!!   5. Temporary files that a killed run leaves (rad-field3.part.vtm, rad-wall.tec.part, rad-field-old.part.tec) are
!!      gone after GROOT_postprocess; other files stay (rad-other.part.tec, and MOSE's field.part.tec and wall.part.tec,
!!      which GROOT does not write).
!!
!! The program stops with an error status if any check fails. The removal at the set-up and the refusal of a value that
!! is not true, nosync or false are checked by run.sh on bin/GROOT.
!! ============================================================
program atomic_output_test
  use iso_fortran_env,         only: R8 => real64
  use GROOT_Config_Types_m,    only: obj_rad_model, obj_io, obj_sim_param
  use GROOT_Assign_Setup,      only: Assign_Setup
  use GROOT_Advanced_Types_m,  only: GROOT_simulation_type
  use GROOT_Global_m
  use GROOT_Mod_Allocate_Data, only: Setup_Data_Structure
  use GROOT_Mod_Metrics,       only: Setup_Metrics
  use GROOT_IO_Solution,       only: Output_Solution_Setup
  use GROOT_IO_Wall,           only: viscous_flag
  use GROOT_Wrap_Postprocess,  only: GROOT_postprocess
  use Lib_ORION_Data

  implicit none

  integer, parameter :: nvar_gas = 8
  character(len=16), parameter :: formats(2) = [character(len=16) :: 'tecplot ascii', 'vtk ascii']
  character(len=*),  parameter :: left(3) = [character(len=24) :: 'rad-field3.part.vtm', 'rad-wall.tec.part', &
                                                                  'rad-field-old.part.tec']
  character(len=*),  parameter :: kept(3) = [character(len=24) :: 'rad-other.part.tec', 'field.part.tec', &
                                                                  'wall.part.tec']
  integer :: nfail = 0
  integer :: n

  obj_sim_param%nthreads = 1
  obj_rad_model%model    = 'const'
  obj_rad_model%eps_wall = 1.0_R8
  obj_rad_model%k_user   = 1.0_R8
  nsc = 1; nsoot = 0; nrans = 0; nscrad = 0; nscdat = 0
  allocate(cfd_species(1:nsc), wm_tab(1:nsc), rad_species(0), ind_species(0))
  cfd_species(1) = 'N2'
  wm_tab(1)      = 28.0_R8
  call Assign_Setup()

  call execute_command_line('rm -rf OUTPUT && mkdir -p OUTPUT/vtk', wait=.true.)

  do n = 1, size(formats)
    write(*,'(/,A)') ' ==== '//trim(formats(n))//' ===='
    call test_format(trim(formats(n)))
  end do
  write(*,'(/,A)') ' ==== leftovers ===='
  call test_leftovers()

  write(*,*)
  if (nfail > 0) then
    write(*,'(A,I0,A)') ' atomic_output: ', nfail, ' check(s) FAILED'
    error stop 1
  end if
  write(*,'(A)') ' atomic_output: all checks passed'

contains

  !! ----------------------------------------------------------
  subroutine check(ok, what)
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: what
    if (ok) then
      write(*,'(A)') '   ok    '//what
    else
      write(*,'(A)') '   FAIL  '//what
      nfail = nfail + 1
    end if
  end subroutine check

  !! The bytes of a file, '' (and there = false) when it cannot be read
  function bytes(file, there) result(buf)
    character(len=*), intent(in)  :: file
    logical,          intent(out) :: there
    character(len=:), allocatable :: buf
    integer :: u, fsize, ios
    buf = ''
    open(newunit=u, file=trim(file), access='stream', form='unformatted', status='old', action='read', iostat=ios)
    there = ios == 0
    if (.not. there) return
    inquire(unit=u, size=fsize)
    deallocate(buf)
    allocate(character(len=fsize) :: buf)
    if (fsize > 0) read(u, iostat=ios) buf
    close(u)
    there = ios == 0
  end function bytes

  !! The output files of a format, joined: the solution and the wall files, and in vtk the block files they list. With
  !! data, only the files that hold the data (not the .vtm), each under its name in the first set of block files
  !! (<block>.vts for <block>.b.vts), so that the two sets of one output compare equal.
  function outputs(fmt, data) result(all)
    character(len=*), intent(in)           :: fmt
    logical,          intent(in), optional :: data
    character(len=:), allocatable :: all
    character(len=:), allocatable :: one, label
    character(len=256) :: names(64)
    integer :: k, m, at
    logical :: there, only_data
    only_data = .false.
    if (present(data)) only_data = data
    m = listed(fmt, names)
    all = ''
    do k = 1, m
      one = bytes(names(k), there)
      call check(there, trim(names(k))//' can be read')
      label = trim(names(k))
      if (only_data) then
        if (index(label, '.vtm') == len(label) - 3) cycle
        at = index(label, '.b.vts')
        if (at > 0 .and. at == len(label) - 5) label = label(:at-1)//'.vts'
      end if
      all = all//'<'//label//'>'//one
    end do
  end function outputs

  !! The files that make the outputs of a format: rad-field and rad-wall, and the block files their .vtm lists
  function listed(fmt, names) result(m)
    character(len=*),   intent(in)  :: fmt
    character(len=256), intent(out) :: names(:)
    integer :: m, u, ios, i1, i2, f
    character(len=512) :: line
    character(len=16), parameter :: stems(2) = [character(len=16) :: 'rad-field', 'rad-wall']
    m = 0
    do f = 1, 2
      if (index(fmt, 'vtk') > 0) then
        m = m + 1; names(m) = 'OUTPUT/'//trim(stems(f))//'.vtm'
        open(newunit=u, file=trim(names(m)), status='old', action='read', iostat=ios)
        if (ios /= 0) cycle
        do
          read(u, '(A)', iostat=ios) line
          if (ios /= 0) exit
          i1 = index(line, 'file="')
          if (i1 == 0) cycle
          i2 = index(line(i1+6:), '"')
          m = m + 1; names(m) = 'OUTPUT/'//line(i1+6:i1+4+i2)
        end do
        close(u)
      else
        m = m + 1; names(m) = 'OUTPUT/'//trim(stems(f))//'.tec'
      end if
    end do
  end function listed

  !! ----------------------------------------------------------
  !! A block of 4 x 3 x 2 cells with a slightly deformed mesh
  subroutine make_block(field, nvar)
    type(orion_data), intent(inout) :: field
    integer,          intent(in)    :: nvar
    integer :: i, j, k, s
    allocate(field%block(1))
    field%block(1)%name = 'Block1'
    field%block(1)%Ni = 4; field%block(1)%Nj = 3; field%block(1)%Nk = 2
    allocate(field%block(1)%mesh(1:3, 0:4, 0:3, 0:2), field%block(1)%vars(1:nvar, 1:4, 1:3, 1:2))
    do k = 0, 2; do j = 0, 3; do i = 0, 4
      field%block(1)%mesh(1,i,j,k) = 0.25_R8*i + 0.01_R8*j
      field%block(1)%mesh(2,i,j,k) = 0.30_R8*j + 0.02_R8*sin(0.5_R8*i)
      field%block(1)%mesh(3,i,j,k) = 0.20_R8*k + 0.01_R8*i
    end do; end do; end do
    do k = 1, 2; do j = 1, 3; do i = 1, 4; do s = 1, nvar
      field%block(1)%vars(s,i,j,k) = 100.0_R8*s + sin(0.37_R8*i + 0.91_R8*j + 1.70_R8*k + 0.13_R8*s)
    end do; end do; end do; end do
  end subroutine make_block

  !! The simulation GROOT_postprocess writes: one block with Ib, k, source and six walls, the values shifted by level
  subroutine make_simulation(sim, level)
    type(GROOT_simulation_type), intent(out) :: sim
    real(R8),                    intent(in)  :: level
    type(orion_data) :: iogas
    integer :: i, j, k, ifa, p, q, nx, ny, nz
    call make_block(iogas, nvar_gas)
    call Setup_Data_Structure(sim%domain, iogas)
    call Setup_Metrics(sim%domain, iogas)
    nx = sim%domain%blk(1)%dim(1); ny = sim%domain%blk(1)%dim(2); nz = sim%domain%blk(1)%dim(3)
    allocate(sim%domain%blk(1)%ka    (1:nx, 1:ny, 1:nz, 0:Ngg))
    allocate(sim%domain%blk(1)%a     (1:nx, 1:ny, 1:nz, 0:Ngg))
    allocate(sim%domain%blk(1)%Ib    (1:nx, 1:ny, 1:nz))
    allocate(sim%domain%blk(1)%source(1:nx, 1:ny, 1:nz))
    sim%domain%blk(1)%a = 1.0_R8
    do k = 1, nz; do j = 1, ny; do i = 1, nx
      sim%domain%blk(1)%Ib(i,j,k)     = level*1.0e3_R8 + sin(0.37_R8*i + 0.91_R8*j + 1.7_R8*k)
      sim%domain%blk(1)%ka(i,j,k,:)   = 0.5_R8 + 0.1_R8*cos(0.21_R8*i + 0.57_R8*j + 0.9_R8*k)
      sim%domain%blk(1)%source(i,j,k) = -level*2.0e4_R8 + 7.0_R8*sin(0.53_R8*i - 0.41_R8*j + 1.1_R8*k)
    end do; end do; end do
    sim%domain%time = level
    do ifa = 1, 6
      sim%domain%blk(1)%face(ifa)%bc = 301
      sim%domain%blk(1)%face(ifa)%T  = 300.0_R8 + 10.0_R8*ifa
      do q = 1, size(sim%domain%blk(1)%face(ifa)%eps, 2)
        do p = 1, size(sim%domain%blk(1)%face(ifa)%eps, 1)
          sim%domain%blk(1)%face(ifa)%eps (p,q) = 0.5_R8 + 0.04_R8*sin(0.7_R8*p + 1.3_R8*q + ifa)
          sim%domain%blk(1)%face(ifa)%Qtot(p,q) = level*1.0e4_R8*ifa + 100.0_R8*sin(0.9_R8*p - 0.4_R8*q)
        end do
      end do
    end do
    if (allocated(viscous_flag)) deallocate(viscous_flag)
    allocate(viscous_flag(1:1, 1:6))
    viscous_flag = .true.
    !! the radiative IOfield, as Wrap_Setup prepares it
    allocate(sim%ORP%block(1))
    sim%ORP%block(1)%Ni = nx; sim%ORP%block(1)%Nj = ny; sim%ORP%block(1)%Nk = nz
    allocate(sim%ORP%block(1)%vars(1:4, 1:nx, 1:ny, 1:nz))
    sim%ORP%block(1)%mesh = iogas%block(1)%mesh
    call Output_Solution_Setup(sim%ORP)
  end subroutine make_simulation

  !! ----------------------------------------------------------
  subroutine test_format(fmt)
    character(len=*), intent(in) :: fmt
    type(GROOT_simulation_type) :: sim1, sim2
    character(len=:), allocatable :: first, failed, in_place, again
    character(len=4) :: ext

    ext = '.tec'
    if (index(fmt, 'vtk') > 0) ext = '.vtm'
    obj_io%sol_format = fmt

    obj_io%atomic_output = 'true'
    call make_simulation(sim1, 1.0_R8)
    call GROOT_postprocess(sim1)
    first = outputs(fmt)

    call execute_command_line('mkdir OUTPUT/rad-field.part'//trim(ext)//' OUTPUT/rad-wall.part'//trim(ext), wait=.true.)
    call make_simulation(sim2, 2.0_R8)
    call GROOT_postprocess(sim2)
    failed = outputs(fmt)
    call check(failed == first, 'temporary names unwritable: the files of the first write kept, byte for byte')

    obj_io%atomic_output = 'false'
    call GROOT_postprocess(sim2)
    in_place = outputs(fmt)
    call check(in_place /= first, 'atomic-output = false, the temporary names unwritable: the files written')

    call execute_command_line('rmdir OUTPUT/rad-field.part'//trim(ext)//' OUTPUT/rad-wall.part'//trim(ext), wait=.true.)
    obj_io%atomic_output = 'true'
    in_place = outputs(fmt, data=.true.)
    call GROOT_postprocess(sim2)
    again = outputs(fmt, data=.true.)
    call check(again == in_place, 'atomic-output = true writes the data that false wrote, byte for byte')
  end subroutine test_format

  !! ----------------------------------------------------------
  subroutine test_leftovers()
    type(GROOT_simulation_type) :: sim
    integer :: k, u
    logical :: there

    do k = 1, size(left)
      open(newunit=u, file='OUTPUT/'//trim(left(k)), status='replace'); write(u,'(A)') 'left'; close(u)
    end do
    do k = 1, size(kept)
      open(newunit=u, file='OUTPUT/'//trim(kept(k)), status='replace'); write(u,'(A)') 'kept'; close(u)
    end do
    obj_io%sol_format    = 'tecplot ascii'
    obj_io%atomic_output = 'true'
    call make_simulation(sim, 3.0_R8)
    call GROOT_postprocess(sim)
    do k = 1, size(left)
      inquire(file='OUTPUT/'//trim(left(k)), exist=there)
      call check(.not. there, trim(left(k))//' removed at the end of the run')
    end do
    do k = 1, size(kept)
      inquire(file='OUTPUT/'//trim(kept(k)), exist=there)
      call check(there, trim(kept(k))//' kept')
    end do
  end subroutine test_leftovers

end program atomic_output_test
