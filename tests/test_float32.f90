! Compare decimal and native stream output against double-precision samples.
! Compile and link with the production four1w.f and transfs2t.f.
program test_float32
  use iso_fortran_env, only: dp=>real64, sp=>real32
  implicit none
  integer, parameter :: n=4,m=4,nt=7
  real(dp), parameter :: dtout=0.123456789123_dp, t0=-0.14159265358_dp
  real(dp), parameter :: scale(m)=[1._dp,-3.e-42_dp,1.e32_dp,-2.e-16_dp]
  real(dp) :: shift(m),work(4*n),raw(nt,m),samples(nt,m),z(m),prev(m),total(m),ref(m)
  real(sp) :: row(m+1),traces(nt,m)
  complex(dp) :: x(n,m),tmp(2*n)
  character(10) :: name(m)
  character(80) :: header
  character(*),parameter :: outfile='float32-test.dat'
  character(*),parameter :: binary='float32-test.bin'
  integer :: i,mode,unit,ios,nbytes
  logical :: exists
  inquire(file=outfile,exist=exists)
  if(exists) error stop 'Use an empty test directory'
  inquire(file=binary,exist=exists)
  if(exists) error stop 'Use an empty test directory'
  shift=0
  name=['a','b','c','d']
  x=0
  x(2,:)=cmplx(1._dp,0.1512345789_dp,dp)*scale
  ! Use the interpolated double-precision trace as the reference for both time operations.
  call transfs2t(n,m,1._dp,t0,0.2_dp,dtout,0._dp,shift,x,raw,tmp,work,1,nt,name,outfile,.false.)
  do mode=0,2
    call transfs2t(n,m,1._dp,t0,0.2_dp,dtout,0._dp,shift,x,samples,tmp,work,mode,nt,name,outfile,.false.)
    call transfs2t(n,m,1._dp,t0,0.2_dp,dtout,0._dp,shift,x,samples(:,1),tmp,work,mode,nt,name,outfile,.true.)
    inquire(file=binary,size=nbytes)
    if(nbytes/=4*nt*m) error stop 'unexpected stream size'
    open(newunit=unit,file=binary,access='stream',form='unformatted',status='old',action='read')
    read(unit)traces
    close(unit)
    open(newunit=unit,file=outfile,status='old',action='read')
    read(unit,'(a)')header
    total=0
    prev=raw(1,:)
    do i=1,nt
      z=raw(i,:)
      select case(mode)
      case(0)
        ref=total
        total=total+dtout*z
      case(1)
        ref=z
      case(2)
        ref=(z-prev)/dtout
        prev=z
      end select
      read(unit,*)row
      if(row(1)/=real(t0+(i-1)*dtout,sp)) error stop 'time precision'
      if(any(row(2:)/=real(ref,sp))) error stop 'waveform precision'
      if(any(traces(i,:)/=row(2:))) error stop 'binary trace layout or precision'
    end do
    read(unit,*,iostat=ios)row
    if(ios>=0) error stop 'unexpected sample'
    close(unit)
  end do
  print *, 'binary32 time and amplitudes verified',3*nt*(m+1)
end program test_float32
