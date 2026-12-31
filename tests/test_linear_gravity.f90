! Exercise the physical ODE matrices, not a duplicate of the mass helper.
! Compile after qpalloc.f, qpdifmats.f, qpdifmatl.f and qpdifmat0.f.
program test_linear_gravity
  use qpalloc
  use iso_fortran_env, only: dp => real64, hp => real128
  use ieee_arithmetic
  implicit none
  real(dp), parameter :: fractions(5) = [0.0_dp,0.125_dp,0.5_dp,0.875_dp,1.0_dp]
  real(dp), parameter :: lower(5) = [3100.,3100.,3100.,3100.,5200.]
  real(dp), parameter :: upper(5) = [2800.,3400.,3100.,3101.,5060.]
  real(dp), parameter :: base(5) = [5900000.,5900000.,5900000.,6370999.,0.]
  real(dp), parameter :: height(5) = [450000._dp,450000._dp,450000._dp,1._dp,3000000._dp]
  real(dp) :: rad, start_g, value(3), delta(3), peak(3), worst(3)
  real(hp) :: rb, h, slope, rho_b, exact, shell, rho, pos
  complex(dp) :: a(6,6)
  integer :: j,k
  character(20) :: mode

  call get_command_argument(1,mode)
  allocate(roup(1),rolw(1),rrup(1),rrlw(1),crrup(1),crrlw(1),cgrlw(1), &
           croup(1),crolw(1),claup(1),clalw(1),cmuup(1),cmulw(1),cvpup(1),cvplw(1))
  lyos=1
  isotherm=.false.
  comi=1.e-7_dp
  comi2=comi**2
  ! Unit coefficients isolate gravity in three independent matrix entries.
  cvpup=1; cvplw=1; claup=0; clalw=0; cmuup=1; cmulw=1
  worst=0
  write(*,'(a)') 'case,solid_max_rel,liquid_max_rel,degree0_max_rel'
  do j=1,size(lower)
    rolw=lower(j); roup=upper(j)
    crolw=rolw; croup=roup
    rrlw=base(j); rrup=base(j)+height(j)
    crrlw=rrlw; crrup=rrup
    start_g=merge(4.25_dp,0._dp,base(j)>0)
    cgrlw=start_g
    rb=base(j)
    rho_b=lower(j)
    slope=(upper(j)-rho_b)/height(j)
    peak=0
    do k=1,size(fractions)
      rad=base(j)+fractions(k)*height(j)
      if(rad==0) cycle  ! The ODE itself has a singular coordinate at the centre.
      pos=rad
      h=pos-rb
      rho=rho_b+slope*h
      ! Integrate in x=s-rb at quadruple precision. Use the solver's G.
      shell=4*acos(-1._hp)*h*(rho_b*(rb**2+rb*h+h**2/3) &
                         +slope*h*(rb**2/2+2*rb*h/3+h**2/4))
      exact=(start_g*rb**2+BIGG*shell)/pos**2
      call qpdifmats(1,3,rad,a)
      value(1)=(real(a(4,1),dp)+2/rad)/real(rho,dp)
      call qpdifmatl(1,3,rad,a)
      value(2)=real(a(1,1),dp)+1/rad
      call qpdifmat0(1,0,rad,a)
      value(3)=(1/rad-real(a(2,1),dp)/4)/real(rho,dp)-real(comi2,dp)*rad/4
      if(.not.all(ieee_is_finite(value))) error stop 'nonfinite gravity'
      delta=real(abs(value-exact)/exact,dp)
      peak=max(peak,delta)
    end do
    worst=max(worst,peak)
    write(*,'(i0,3(",",es24.16e3))') j,peak
  end do
  if(any(worst>5.e-14_dp).and.mode/='--measure-old') error stop 'gravity inconsistent with shell mass'
end program test_linear_gravity
