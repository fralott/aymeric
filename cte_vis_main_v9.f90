module shared_data
! Mathematical constants
  real, parameter :: pi=3.1415927
  complex, parameter :: ci=(0.,1.),c1=(1.,0.)
! Non dimensionnal constants:
  real :: zrid           ! Hauteur de l'obstacle
  real :: zil            ! Inner layer depth
  real :: ztemp,ztemp2
!  Versions of the programme:
  logical :: lout  ; integer :: iout! Control outputs
! Integer controlling dynamics and boundary condition:
  integer :: icond    ! 0 for linear 1 for nonlinear 2 for curved
  integer, parameter :: iim=1024             ! Horizontal grid size
! integer, parameter :: iim=2048             ! Horizontal grid size
!  Cosmetics for vertical profiles of MF (version: VM)
  integer, parameter :: lsmo=2
  integer, parameter :: ijump=20
  real ::  xlen,zlen                       ! Longueur et hauteur du domain.
  integer :: llm                           ! Vertical grid size. 
  character(len=36) ::  filename
  integer :: ii,jj,iijj,ll,kk                       ! looping integers
  logical :: logic,lfirst                      ! tests
!
!  Tableaux pour les programmes d'inversion de matrice, FFT, ect
!
  complex, dimension(2) :: fdet
  complex, dimension(iim)  ::  cvec,cinv,ctest 
  integer :: ipvt(iim)     !  Integer array needed to inverse CWJK
!integer :: info            ! Measure if the inversion is feasible
  real :: rcond               ! an estimate of the reciprocal condition of  cdet
  real, dimension(2*iim) :: w1,w2   !  Work array for the fft
  integer, dimension(15) :: ifac    !  Work array for the fft

! *********************************************************************
  complex, dimension(iim) :: aa,bb  !  aa, bb entering in hyp. functions
  complex :: cc                     !  cc entering in the hyp. functions
! *********************************************************************
  complex, dimension(iim)  :: crefl,ctanh,cvitw,cvitu,cbuoy             !  Reflection coefficient
  complex, dimension(iim)  :: cpressw,cpressu,cpressb             !  Reflection coefficient
!real, dimension(iim)  :: flusol,fluinf           !  Verification des calculs de reflection
  real ::    zm                 !  Vertical wavenumber for Z>>1
  complex :: zmu                !  mu from BB67 (sqrt(J-0.25))
  complex, dimension(iim) :: a1,a2,a3,a4     ! Ai's
  complex, dimension(iim) :: oa1,oa2,oa3,oa4 ! ai's on outer variables
  complex, dimension(iim) :: ta1,ta2         ! ai's on inner variables
  complex, dimension(iim) :: b1,b2,b3,b4      !  B1 and B2, needed to compute reflections
  complex, dimension(iim) :: det, cm ! Determinent, vertical wavenumber

! Grille et montagne
  real :: dx,dz,dk,dzmin,dzmax       ! Resolutions domaines physique et spectral
  integer :: lmax
  real, dimension(iim) :: xx,xk ! Grille et nombre d'onde horizontaux
  real, dimension(iim) :: del,tiz  ! Haut couche limite, altitude en var. intérieure.
  real, dimension(iim) :: zh,zhx       !  Hauteur montagne et sa derive
  real, dimension(iim) :: psol !  Surface pressure 
  real, dimension(iim) :: usol,wsol,bsol,ssol   !  Surface winds and co
!real, dimension(iim) :: psth,usth,wsth,bsth,rsth,uzsth,bzsth  ! Theoric surface values
  real ::     zth      ! Hauteur montagne en variable interieure
  complex, dimension(iim) ::  cfa,cfb,cfc    ! Fonctions f(k)
  real, dimension(12) :: visc
  real, allocatable :: zz(:),rr(:)          ! Vertical grid
  real, allocatable :: u0(:),u0z(:),u0zz(:),psi0(:),lamb(:) ! Background wind and shears
  real, allocatable :: b0(:),b0z(:),p0(:) ! Background stratification and pressure
  real, allocatable :: udel(:),bzdel(:) ! Wind and buoyancy at inner layer height
  real, allocatable :: uzhi(:),bzhi(:) ! Wind and buoyancy at inner layer height
  real, allocatable :: zhi(:),zlam0(:) ! Wind and buoyancy at inner layer height

! Disturbance fields
  real, allocatable :: vitw(:,:),vitu(:,:),buoy(:,:),pres(:,:),vort(:,:),shea(:,:),disp(:,:),stab(:,:)
  real, allocatable :: wwav(:,:),uwav(:,:),bwav(:,:),pwav(:,:),swav(:,:),dwav(:,:),twav(:,:)
  real, allocatable :: wone(:,:),uone(:,:),bone(:,:),pone(:,:),sone(:,:),tone(:,:),done(:,:)
  real, allocatable :: utwo(:,:),wtwo(:,:),usto(:,:)  ! Stockes, or pseudo stockes drift...
  real, allocatable :: acti(:,:),fx(:,:),fz(:,:),psi(:,:)
  real, allocatable :: gwstr(:),gwpre(:),gwvis(:)     !  Gravity wave stress:
  real, allocatable :: zalt(:,:),rho(:,:)
  real, allocatable :: ualt(:,:),balt(:,:),walt(:,:),palt(:,:)
  complex, allocatable :: cufou(:,:),cwfou(:,:),cpfou(:,:)
end module shared_data

program mount_wave

!
!**************************
!  0.  COMPILATION 
!
!****************************
!  1.  Declarations
!****************************

!Prantl, Richardon number, small parameter, boundary layer depth:
use viscous_m, only: zro,zj,zdelj,eps,zlam,vonk,prt       
use viscous_m, only: zdel,sld,zdeb,za
use viscous_m, only: ishear,ihydro
use viscous_m, only: viscous,vis1,vis2,vis3,vis4,visf,viscousf
use viscous_m, only: hanksol,bab1,bab2,hypsol,zfunc
use nr, only: hypgeo

use shared_data

implicit none

complex :: cgamma

!  Complex numbers to recover JAS07


!  Complex vectors needed to solve the problem with nonlinear boundary
!  condition

complex, dimension(iim) :: cdet
complex, dimension(iim) :: cw1,cu1,cb1,cw2,cu2,cb2,cw3,cu3,cb3,cw4,cu4,cb4
!complex, dimension(iim,iim) :: cma,cmb,cmc,cmd,cme,cmf,cmh,cm1,cm2,cm3,cm4,cm5
complex, dimension(iim) :: cwa,cua,cba,cwb,cub,cbb,cwc,cuc,cbc
complex, dimension(iim) :: cwf,cuf,cbf 

!real, dimension(2) :: TG_test
real, dimension(3) :: pfunc
! Cosmetics prints, synthetic diagnostics: 
real :: zmin,zmax,mdrag,gdrag,gwmax,umea,wmea,tdrag,ulow,bvlow,windup,window
!integer :: lgwmin
!real :: adtr,bdtr
real, allocatable :: sto2d(:)
!  PARAMETERS PROVIDED BY A NAMELIST
      integer hydro
      real zric,dric,zvisc,zbly,ridge,zrou,zmix
      namelist /aymeric/iout,hydro,zric,dric,zvisc,zbly,ridge,zrou,zmix

!**************************
! 2. Initialisations
!**************************

! 2.1 Constant
!*****************************
! Fixed in v7:
xlen=acos(-1.)*150.!  Domain horizontal length (long means good spectral resolution)
if(iim.le.100)xlen=50.
xlen=100.
eps=0.001   ! smallest grid distance
zlen=10.   ! Domain vertical depth (total)
zj  = 1.   ! Richardson number
zdelj=1.
sld =1.    ! Shear layer depth
zro=0.001  ! Roughness length
zlam=0.01  ! Mixing length in the far field
zrid=0.001 ! Hauteur de l'obstacle
vonk=0.4   ! Von Karmann contant
zdeb=4.    ! starting point for ode integration
prt=2.0
! default values, not used....
ishear=1   ! Profiles with curvatures
icond=2    ! Boundary condition type

! 2.2) Acquire physical parameters provide by namelist.
!***************************************************** 

    OPEN(UNIT=33,FILE='namelist.nml',ACTION = 'READ',POSITION='REWIND')
    READ(33,NML=aymeric)
    CLOSE(33)
    zj=zric;zdelj=dric;zdeb=zvisc;sld=zbly;zrid=ridge;zro=zrou;zlam=zmix;ihydro=hydro
    lout=.false.;if(iout.eq.1)lout=.true.

!  2.3)  Inner layer and critical level depth:
!*********************************************

!zil=zlam**(2./3.)  !  Inner layer depth
zil=zlam  !  Inner layer depth
!za=zro-zlam/vonk*log(2.*sinh(vonk*zro/zlam)) ! Linear wind cross 0 at -za
za=0.

!  2.4)  Grid construction orography
!************************************

dx=xlen/float(iim);dk=2.*pi/xlen
do ii=1,iim 
xx(ii)=(ii-float(iim+1)/2.)*dx        !  Horizontal grid
zh(ii)=zrid*exp(-xx(ii)**2/2.)        !  Gaussian ridge
zhx(ii)=-xx(ii)*zrid*exp(-xx(ii)**2/2.)
enddo
do ii=1,iim/2+1;xk(ii)=(ii-1)*dk;enddo;xk(1)=eps*dk    ! Horizontal wavenumber
do ii=iim/2+2,iim;xk(ii)=-xk(iim+2-ii);enddo
do ii=2,iim; del(ii)=zil/(abs(xk(ii)))**(1./3.);enddo;del(1)=del(2) ! Inner layer depth

!  Vertical grid:

dzmax=0.05;dzmin=zrid/10.;zmin=0.
do ll=2,2000;dz=(1.-tanh((zmin/zrid-10.)))/2.*dzmin &
               +(1.+tanh((zmin/zrid-10.)))/2.*dzmax ; zmax =zmin+dz 
!print *,ll,zmin,dz
if(zmax.ge.zlen.and.zmin.lt.zlen) then
if(lout)print *,'llm should equal',ll,zmax;lmax=ll;endif;zmin=zmax;enddo
if(lout)print *,'dzmax and dzmin:',dzmax,dzmin

if(lmax.eq.0) then ; print *,'llm should  be greater than 2000!'; stop;endif
llm=lmax
allocate(zz(llm),rr(llm)) 
zz(1)=0.; print *,' What is going on?',dzmin, dzmax
do ll=2,llm;dz= (1.-tanh((zz(ll-1)/zrid-5.)))/2.*dzmin &
               +(1.+tanh((zz(ll-1)/zrid-5.)))/2.*dzmax
zz(ll)=zz(ll-1)+dz ! print*,ll,zz(ll),dz
enddo; rr(:)=tanh(zz(:))**2

! 2.5) Background flows, definition of inner layer and critical level depths, cases with alpha=2
!***********************************************************************************************

allocate(u0(llm),u0z(llm),u0zz(llm),psi0(llm),b0(llm),b0z(llm),p0(llm))
allocate(udel(iim),bzdel(iim))

u0(:)=sld*tanh(zz(:)/sld)
u0z(:)=(1.-u0(:)**2/sld**2); u0zz(:)=-2./sld**2*u0(:)*u0z(:)
b0(:)=(zj+zdelj)*zz(:)-zdelj*sld*(tanh(zz(:)/sld)+1./3.*tanh(zz(:)/sld)**3)
b0z(:)=zj+zdelj*tanh(zz(:)/sld)**4
p0(1)=0.
do ll=2,llm;p0(ll)=p0(ll-1)+(b0(ll)+b0(ll-1))/2.*(zz(ll)-zz(ll-1));enddo
udel(:)=sld*tanh(del(:)/sld);bzdel(:)=zj+zdelj*tanh(del(:)/sld)**4  ! alpha=2

allocate(zalt(iim,llm),rho(iim,llm))
allocate(ualt(iim,llm),balt(iim,llm),walt(iim,llm),palt(iim,llm))
    do ll=1,llm;pfunc=zfunc(zz(ll));zalt(:,ll)=zz(ll)+zh(:)*pfunc(1)
    rho(:,ll)=1.+zh(:)*pfunc(2);enddo
ualt(:,:)=sld*tanh(zalt(:,:)/sld) 
balt(:,:)=(zj+zdelj)*zalt(:,:)-zdelj*sld*&
          (tanh(zalt(:,:)/sld)+1./3.*tanh(zalt(:,:)/sld)**3)
palt(:,1)=0.;do ll=2,llm
palt(:,ll)=palt(:,ll-1)+(balt(:,ll)+balt(:,ll-1))/2.*(zalt(:,ll)-zalt(:,ll-1));enddo

do ii=1,iim;do ll=1,llm;pfunc=zfunc(zalt(ii,ll))
walt(ii,ll)=-ualt(ii,ll)/rho(ii,ll)*pfunc(1)*zhx(ii)
!walt(ii,ll)=-u0(ll)*pfunc(1)*zhx(ii)
enddo;enddo

! Archive Backgound profiles

if(lout)then; filename='uback_prof.dat';open(32,file=filename)
do ll=2,llm;write(32,*)u0(ll),zz(ll);enddo;write(32,*)'   '
close(32);endif
if(lout)then; filename='strat_prof.dat';open(32,file=filename)
do ll=2,llm;write(32,*)sqrt(b0z(ll)),zz(ll);enddo;write(32,*)'   '
close(32);endif
if(lout)then; filename='rich_prof.dat';open(32,file=filename)
do ll=2,llm;if(u0z(ll).ge.1.e-5)write(32,*)b0z(ll)/u0z(ll)**2,zz(ll);enddo;write(32,*)'   '
close(32);endif
! Archive Scorer:
if(lout)then; filename='scor_prof.dat'; open(33,file=filename)
do ll=2,llm;write(33,*)sqrt(b0z(ll)/u0(ll)**2-u0zz(ll)/u0(ll)),zz(ll);enddo;write(33,*)' '
close(33); endif

!***************************************
! 3. Inviscid and viscous solutions used
!***************************************
! 3.1) Matching parameter: a1, a2, a3, a4 from Haenkel Hypergeometric inviscid
!      homogeneous solutions.
!*******************************************************************
if(zdelj.ge.2.25)then;print *,'STOP: ZDELJ GE 2.25 not checked yet';stop;endif
if(zdelj+zj.lt.0.)then;print *,'STOP: ZDELJ+ZJ LT 0.';stop;endif
if(zj.ge.0.25) then;zmu=sqrt(abs(zj-0.25));else;zmu=ci*sqrt(abs(zj-0.25));endif
  do ii=2,iim/2+1
  if(ihydro.eq.1) zm=xk(ii)**2*sld**2-zj-zdelj ! Non-hydrostatic
  if(ihydro.eq.0) zm=-zj-zdelj                 ! Hydrostatic  
  if(zm.ge.0)then; cm(ii)=sqrt(zm); else; cm(ii)=-sign(1.,xk(ii))*ci*sqrt(-zm);endif
! aa(ii)=+5./4.+ci*zmu/2.-cm(ii)/2.
  aa(ii)=+1./2.+ci*zmu/2.+sqrt(2.25-zdelj)/2.-cm(ii)/2.
! bb(ii)=-1./4.+ci*zmu/2.-cm(ii)/2.
  bb(ii)=+1./2.+ci*zmu/2.-sqrt(2.25-zdelj)/2.-cm(ii)/2.
  cc=1.+ci*zmu
  if(xk(ii).le.1.and.xk(ii+1).ge.1.and.lout)print *,' cm:',cm(ii),cc-aa(ii)-bb(ii)
!  Calculation of the Big A's and Big B's
  call test_neg_int(bb(ii)-cc+1.,logic);if(logic.and.ii.gt.1)goto 111
  call test_neg_int(aa(ii)+bb(ii)-cc,logic);if(logic.and.ii.gt.1)goto 111
  call test_neg_int(bb(ii),logic);if(logic.and.ii.gt.1)goto 111
  call test_neg_int(aa(ii),logic);if(logic.and.ii.gt.1)goto 111
  call test_neg_int(aa(ii)-cc+1.,logic);if(logic.and.ii.gt.1)goto 111
! Big Ai's in Appendix
  a1(ii)=cgamma(cc)*cgamma(cc-aa(ii)-bb(ii))/cgamma(cc-aa(ii))/cgamma(cc-bb(ii))
  a2(ii)=cgamma(2.-cc)*cgamma(cc-aa(ii)-bb(ii))/cgamma(1.-aa(ii))/cgamma(1.-bb(ii))
  a3(ii)=cgamma(cc)*cgamma(aa(ii)+bb(ii)-cc)/cgamma(aa(ii))/cgamma(bb(ii))
  a4(ii)=cgamma(2.-cc)*cgamma(aa(ii)+bb(ii)-cc)/cgamma(aa(ii)-cc+1.)/cgamma(bb(ii)-cc+1.)
  a1(ii)=a1(ii)*2**(-cm(ii))                     
  a2(ii)=a2(ii)*2**(-cm(ii))                     
  a3(ii)=a3(ii)*2**(+cm(ii))                     
  a4(ii)=a4(ii)*2**(+cm(ii))                     
!  Small ai's
  det(ii)=a1(ii)*a4(ii)-a2(ii)*a3(ii)
  oa1(ii)=+a1(ii)/det(ii)*sld**(-0.5+ci*zmu)
  oa2(ii)=-a2(ii)/det(ii)*sld**(-0.5-ci*zmu)
  oa3(ii)=-a3(ii)/det(ii)*sld**(-0.5+ci*zmu)
  oa4(ii)=+a4(ii)/det(ii)*sld**(-0.5-ci*zmu)
  goto 112 ; 111 continue; if(lout)print *,'rectification en k= ',xk(ii)
  det(ii)=det(ii-1); oa1(ii)=(999.9999,999.999); oa2(ii)=(999.9999,999.999)
  oa3(ii)=(999.9999,999.999); oa4(ii)=(999.9999,999.999)
  112 continue; enddo
  do ii=3,iim/2+1
  if(oa1(ii).eq.(999.9999,999.999))then
  oa1(ii)=oa1(ii-1); oa2(ii)=oa2(ii-1);oa3(ii)=oa3(ii-1);oa4(ii)=oa4(ii-1)
  a1(ii)=a1(ii-1); a2(ii)=a2(ii-1);a3(ii)=a3(ii-1);a4(ii)=a4(ii-1)
  cm(ii)=cm(ii-1)
  endif
  enddo
  do ii=2,iim/2+1
! Inner values
  ta1(ii)=oa1(ii)/xk(ii)*del(ii)**(-0.5-ci*zmu)
  ta2(ii)=oa2(ii)/xk(ii)*del(ii)**(-0.5+ci*zmu)
  enddo
!  Rectification: integration of the viscous solutions 1 and 2 requires complex
!  functions of z.
if(zj.lt.0.25) then; ta1(:)=ta1(:)/(1.,1.)*sqrt(2.)
                     ta2(:)=ta2(:)/(1.,1.)*sqrt(2.); endif
!
  if(lout)then;print *,'ais done....'; filename='tais_kall.dat'
  open(34,file=filename);do ii=2,iim/2+1; write(34,301)xk(ii),&
  sqrt(real(ta1(ii)*conjg(ta1(ii)))),sqrt(real(ta2(ii)*conjg(ta2(ii))))
! sqrt(real(oa1(ii)*conjg(oa1(ii)))),sqrt(real(oa2(ii)*conjg(oa2(ii)))),&
! sqrt(real(oa3(ii)*conjg(oa3(ii)))),sqrt(real(oa4(ii)*conjg(oa4(ii))))
  enddo;close(34)
  endif;301  format(1x,f7.3,4(2(3X,E10.4,2X)))

!**********************************************************************
! 4. Surface values evaluated, harmonics by harmonics
!**********************************************************************

!chi:1,2 ; u:3,4 ; xsi:5,6 ; b:7,8 ; w:9,10 ; p:11,12
!Linear inversions need values at the surface only, this will be odd
!print *,' Surface values start long if icond=1, here icond =',icond
  cw1=0.;cu1=0.;cb1=0.;cw2=0.;cu2=0.;cb2=0.;cw3=0.;cu3=0.;cb3=0.
  cw4=0.;cu4=0.;cb4=0.;cuf=0.;cwf=0.;cbf=0.
!  if(lout)print *,'Viscous solution in ii=:',ii
!  print *,'viscous 1:'
  do jj=2,iim/2+1;lfirst=.true.
  zdel=del(jj);zth=zh(1)/del(jj);visc=viscous(zth,vis1,lfirst)
  cw1(jj)=visc(9)+ci*visc(10);cu1(jj)=visc(3)+ci*visc(4)
  cb1(jj)=visc(7)+ci*visc(8)
  enddo
!  print *,'viscous 2:'
  do jj=2,iim/2+1;lfirst=.true.
  zdel=del(jj);zth=zh(1)/del(jj);visc=viscous(zth,vis2,lfirst)
  cw2(jj)=visc(9)+ci*visc(10);cu2(jj)=visc(3)+ci*visc(4)
  cb2(jj)=visc(7)+ci*visc(8)
  enddo

!  print *,'viscous 3:'
  do jj=2,iim/2+1;lfirst=.true.
  zdel=del(jj);zth=zh(1)/del(jj);visc=viscous(zth,vis3,lfirst)
  cw3(jj)=visc(9)+ci*visc(10);cu3(jj)=visc(3)+ci*visc(4)
  cb3(jj)=visc(7)+ci*visc(8)
  enddo

!  print *,'viscous 4:'
  do jj=2,iim/2+1;lfirst=.true.
  zdel=del(jj);zth=zh(1)/del(jj);visc=viscous(zth,vis4,lfirst)
  cw4(jj)=visc(9)+ci*visc(10);cu4(jj)=visc(3)+ci*visc(4)
  cb4(jj)=visc(7)+ci*visc(8)
  enddo


! Build solutions that match the outer solution 
  do jj=2,iim/2+1
  cua(jj)=ta1(jj)*cu1(jj)+ta2(jj)*cu2(jj)
  cwa(jj)=ta1(jj)*cw1(jj)+ta2(jj)*cw2(jj)
  cba(jj)=ta1(jj)*cb1(jj)+ta2(jj)*cb2(jj)
  cub(jj)=cu3(jj);cuc(jj)=cu4(jj)
  cwb(jj)=cw3(jj);cwc(jj)=cw4(jj)
  cbb(jj)=cb3(jj);cbc(jj)=cb4(jj)
  enddo

! W inner form expressed in term of outer variables:
  do jj=2,iim/2+1; cwa(jj)=xk(jj)*del(jj)*cwa(jj)
  cwb(jj)=xk(jj)*del(jj)*cwb(jj); cwc(jj)=xk(jj)*del(jj)*cwc(jj)
  enddo


! Negative non-infinite wavelength
do jj=iim/2+2,iim
cwb(jj)=conjg(cwb(iim+2-jj))
cwc(jj)=conjg(cwc(iim+2-jj));cwa(jj)=conjg(cwa(iim+2-jj))
cub(jj)=conjg(cub(iim+2-jj));cuc(jj)=conjg(cuc(iim+2-jj))
cua(jj)=conjg(cua(iim+2-jj))
cbb(jj)=conjg(cbb(iim+2-jj));cbc(jj)=conjg(cbc(iim+2-jj))
cba(jj)=conjg(cba(iim+2-jj));enddo

!  Particular at the surface:
cvec(:)=walt(:,1)*c1
call cffti1(iim,w2,ifac)   !  Needed to initialize the fft (first call)
call cfftf1(iim,cvec,w1,w2,ifac);cwf=cvec/float(iim)
cvec(:)=(ualt(:,1)-u0(1))*c1
call cfftf1(iim,cvec,w1,w2,ifac);cuf=cvec/float(iim)
cvec(:)=(balt(:,1)-b0(1))*c1
call cfftf1(iim,cvec,w1,w2,ifac);cbf=cvec/float(iim)

cdet(:)=cwa(:)*(cub(:)*cbc(:)-cbb(:)*cuc(:)) &
         -cua(:)*(cwb(:)*cbc(:)-cbb(:)*cwc(:)) &
         +cba(:)*(cwb(:)*cuc(:)-cub(:)*cwc(:))
cfa(:)=-(                                        &
          cwf(:)*(cub(:)*cbc(:)-cbb(:)*cuc(:)) &
         -cuf(:)*(cwb(:)*cbc(:)-cbb(:)*cwc(:)) &
         +cbf(:)*(cwb(:)*cuc(:)-cub(:)*cwc(:)) &
       )/cdet(:)
cfb(:)=-(                                        &
          cwa(:)*(cuf(:)*cbc(:)-cbf(:)*cuc(:)) &
         -cua(:)*(cwf(:)*cbc(:)-cbf(:)*cwc(:)) &
         +cba(:)*(cwf(:)*cuc(:)-cuf(:)*cwc(:)) &
       )/cdet(:)
cfc(:)=-(                                        &
          cwa(:)*(cub(:)*cbf(:)-cbb(:)*cuf(:)) &
         -cua(:)*(cwb(:)*cbf(:)-cbb(:)*cwf(:)) &
         +cba(:)*(cwb(:)*cuf(:)-cub(:)*cwf(:)) &
       )/cdet(:)
if(lout) print *,'Curved inversion finished!'
if(lout)then;filename='fofk_func.dat'
   open(42,file=filename);401 format(1x,f10.5,2(3X,e10.3,1X,E10.3))
   do ii=2,iim/2
   write(42,401)xk(ii),sqrt(real(cfa(ii)*conjg(cfa(ii)))),&
   sqrt(real(cfb(ii)*conjg(cfb(ii)))),sqrt(real(cfc(ii)*conjg(cfc(ii))))
enddo;close(42); endif


!***********************
!  6:  Reconstruction  *
!*******!****************
!********************************************************************************************

allocate(vitw(iim,llm),vitu(iim,llm),buoy(iim,llm),wwav(iim,llm),dwav(iim,llm),disp(iim,llm))
allocate(uwav(iim,llm),bwav(iim,llm),pres(iim,llm),psi(iim,llm),vort(iim,llm))
allocate(uone(iim,llm),wone(iim,llm),bone(iim,llm),pone(iim,llm),sone(iim,llm),tone(iim,llm))
allocate(wtwo(iim,llm))
allocate(done(iim,llm),utwo(iim,llm),usto(iim,llm))
allocate(pwav(iim,llm),swav(iim,llm),twav(iim,llm))
allocate(acti(iim,llm),fx(iim,llm),fz(iim,llm),shea(iim,llm),stab(iim,llm))
allocate(gwstr(llm),gwpre(llm),gwvis(llm))
allocate(cufou(iim/2,llm),cwfou(iim/2,llm),cpfou(iim/2,llm))

call reconstruction

!****************************
!  7: Storage and diagnostics
!****************************

!  Vertical profile of momentum fluxes:
if(lout)then; filename='FZ.dat';open(43,file=filename)
  do ll=1,llm;gwmax=0.;pfunc=zfunc(zz(ll));do ii=1,iim
  gwmax=gwmax-dx*uwav(ii,ll)*wwav(ii,ll) &
             +dx*pwav(ii,ll)*zhx(ii)*pfunc(1);enddo
  write(43,*)gwmax,zz(ll);enddo;write(43,*)' '
  do ll=1,llm;gwmax=0.;pfunc=zfunc(zz(ll));do ii=1,iim
  gwmax=gwmax-dx*uwav(ii,ll)*wwav(ii,ll) &
             +dx*pwav(ii,ll)*zhx(ii)*pfunc(1)&      
             -dx*u0(ll)*pfunc(2)*zh(ii)*wwav(ii,ll); enddo
  write(43,*)gwmax,zz(ll);enddo;write(43,*)' '
  close(43)
endif

!  Surface drag as a function of wavenumber
cvec(:)=zh(:)*c1
call cffti1(iim,w2,ifac)   !  Needed to initialize the fft (first call)
call cfftf1(iim,cvec,w1,w2,ifac);cvec=cvec/float(iim)
if(lout)then; filename='drag_wavn.dat'
pfunc=zfunc(zz(2))
open(45,file=filename)
  !write(45,*)iim,xlen,zlam,zro,zj,sld
  allocate(sto2d(iim/2-1))
  !do ii=2,iim/2;sto2d(ii-1)=xk(ii);enddo;write(45,*)sto2d
  do ii=2,iim/2;sto2d(ii-1)=&
  -real(ci*xk(ii)*cpfou(ii-1,2)*conjg(cvec(ii))+cufou(ii-1,2)*conjg(cwfou(ii-1,2)))
   write(45,*)xk(ii),sto2d(ii-1)
  enddo
  !write(45,*)sto2d
  deallocate(sto2d)
close(45);endif

! Radiated stress as a function of wavenumber
if(lout)then; filename='strs_wavn.dat'
open(46,file=filename)
!write(46,*)iim,xlen,zlam,zro,zj,sld
pfunc=zfunc(zz(llm-1))
  allocate(sto2d(iim/2-1))
!  do ii=2,iim/2;sto2d(ii-1)=xk(ii);enddo;write(46,*)sto2d
  do ii=2,iim/2;sto2d(ii-1)=&
  -real(ci*xk(ii)*cpfou(ii-1,llm-1)*conjg(cvec(ii))*pfunc(1)+cufou(ii-1,llm-1)*conjg(cwfou(ii-1,llm-1)))
   write(46,*)xk(ii),sto2d(ii-1)
  enddo
! write(46,*)sto2d
  deallocate(sto2d)
close(46);endif

!  Vertical profile of wave Reynolds stress:
if(lout)then; filename='strs_profs_wavn.dat'
cvec(:)=zh(:)*c1
call cffti1(iim,w2,ifac)   !  Needed to initialize the fft (first call)
call cfftf1(iim,cvec,w1,w2,ifac);cvec=cvec/float(iim)
open(46,file=filename)
do ii=2,iim/2,10
do ll=1,llm;pfunc=zfunc(zz(ll))
write(46,*)-real(ci*xk(ii)*cpfou(ii-1,ll)*conjg(cvec(ii))*pfunc(1)+cufou(ii-1,ll)*conjg(cwfou(ii-1,ll))),zz(ll)
enddo
write(46,*)' '
enddo;close(46)
endif

! Vertical wavenumber spectra
if(lout)then; filename='vitw_wavn.dat'
open(46,file=filename)
!write(46,*)iim,xlen,zlam,zro,zj,sld
  allocate(sto2d(iim/2-1))
!  do ii=2,iim/2;sto2d(ii-1)=xk(ii);enddo;write(46,*)sto2d
  do ll=1,llm-1;if(zz(ll+1).gt.2.*sld.and.zz(ll).le.2.*sld)then
  do ii=2,iim/2;sto2d(ii-1)=&
  +real(cwfou(ii-1,ll)*conjg(cwfou(ii-1,ll)))
   write(46,*)xk(ii),sto2d(ii-1)
  enddo;endif;enddo
! write(46,*)sto2d
  deallocate(sto2d)
close(46);endif

!! Surface drag from FFT
mdrag=0. ; do ii=1,iim ; mdrag=mdrag+zh(ii)**2 ; enddo
tdrag=0. ; do ii=1,iim ; tdrag=tdrag+real(cvec(ii)*conjg(cvec(ii))) ; enddo
print *,'Check of square:',mdrag/float(iim),tdrag
mdrag=0.;do ii=2,iim/2-1;mdrag=mdrag-real(ci*xk(ii)*cpfou(ii-1,2)*conjg(cvec(ii))+&
                                         cufou(ii-1,2)*conjg(cwfou(ii-1,2)));enddo
print *,'Mdrag from FFT:',mdrag*2*xlen

!  Surface drag and wave Reynolds stress:
  ll=1 ;mdrag=0.;pfunc=zfunc(zz(ll));do ii=1,iim
  mdrag=mdrag+dx*uwav(ii,ll)*wwav(ii,ll) &
             -dx*pwav(ii,ll)*zhx(ii)*pfunc(1);enddo
  ll=llm-1 ;gdrag=0.;pfunc=zfunc(zz(ll));do ii=1,iim
  gdrag=gdrag+dx*uwav(ii,ll)*wwav(ii,ll) &
             -dx*pwav(ii,ll)*zhx(ii)*pfunc(1);enddo
print 544,'Drag=',-mdrag,'Flux=',-gdrag,'Rich=',zj,'Slop=',zrid,&
          'Roug=',zro,'Inner layer=',zlam
544 format(a5,E9.3,1x,a5,E9.3,1x,a5,f4.2,1x,a5,f5.3,1x,a5,f6.5,1x,a5,f6.4,1x,a5,f6.4)

!*****************************************************************
!
!  Back on the regular grid
!
!****************************************************************

do ll=1,llm
vitu(:,ll)=uwav(:,ll)+u0(ll)
shea(:,ll)=swav(:,ll)+u0z(ll)
stab(:,ll)=twav(:,ll)+b0z(ll)
disp(:,ll)=dwav(:,ll)+zz(ll)
buoy(:,ll)=bwav(:,ll)+b0(ll)
pres(:,ll)=pwav(:,ll)+p0(ll)
!pfunc=zfunc(zz(ll)); vitw(:,ll)=vitw(:,ll)+u0(ll)*zhx(:)*pfunc(1)
! Not exact but ensure impermeability on the graphs
pfunc=zfunc(zz(ll)); vitw(:,ll)=wwav(:,ll)/rho(:,ll)+vitu(:,ll)*zhx(:)*pfunc(1)
!pfunc=zfunc(zz(ll)); vitw(:,ll)=wwav(:,ll)-walt(:,ll)
!Correct linear function:
pfunc=zfunc(zz(ll)); wtwo(:,ll)=wwav(:,ll)+u0(ll)*zhx(:)*pfunc(1)
enddo    !   Fin boucle sur l'altitude....

 uone=vitu; bone=buoy;pone=pres;done=disp;tone=stab;sone=shea
 
do ll=1,llm;pfunc=zfunc(zz(ll))
wone(:,ll)=vitw(:,ll)
utwo(:,ll)=vitu(:,ll)-u0(ll);enddo

  vitu=9999.;vitw=0.;buoy=0.;pres=0.;shea=0.;stab=0.
  uwav=0.;wwav=0.;bwav=0.;pwav=0.;swav=0.;twav=0.;usto(:,:)=0.
  do ii=1,iim;do ll=1,llm
     do kk=1,llm-1; if(zz(ll).gt.zalt(ii,kk).and.zz(ll).le.zalt(ii,kk+1))then
     vitu(ii,ll)=uone(ii,kk)+(zz(ll)-zalt(ii,kk))/(zalt(ii,kk+1)-zalt(ii,kk)) * &
                             (uone(ii,kk+1)-uone(ii,kk))
     vitw(ii,ll)=wone(ii,kk)+(zz(ll)-zalt(ii,kk))/(zalt(ii,kk+1)-zalt(ii,kk)) * &
                             (wone(ii,kk+1)-wone(ii,kk))
     wwav(ii,ll)=wtwo(ii,kk)+(zz(ll)-zalt(ii,kk))/(zalt(ii,kk+1)-zalt(ii,kk)) * &
                             (wtwo(ii,kk+1)-wtwo(ii,kk))
     buoy(ii,ll)=bone(ii,kk)+(zz(ll)-zalt(ii,kk))/(zalt(ii,kk+1)-zalt(ii,kk)) * &
                             (bone(ii,kk+1)-bone(ii,kk))
     pres(ii,ll)=pone(ii,kk)+(zz(ll)-zalt(ii,kk))/(zalt(ii,kk+1)-zalt(ii,kk)) * &
                             (pone(ii,kk+1)-pone(ii,kk))
     shea(ii,ll)=sone(ii,kk)+(zz(ll)-zalt(ii,kk))/(zalt(ii,kk+1)-zalt(ii,kk)) * &
                             (sone(ii,kk+1)-sone(ii,kk))
     stab(ii,ll)=tone(ii,kk)+(zz(ll)-zalt(ii,kk))/(zalt(ii,kk+1)-zalt(ii,kk)) * &
                             (tone(ii,kk+1)-tone(ii,kk))
     usto(ii,ll)=utwo(ii,kk)+(zz(ll)-zalt(ii,kk))/(zalt(ii,kk+1)-zalt(ii,kk)) * &
                             (utwo(ii,kk+1)-utwo(ii,kk))
     endif; enddo
  enddo
  enddo

! Not allocated values:
  do ll=1,llm;do ii=1,iim
  if(vitu(ii,ll).eq.9999.)then
  vitu(ii,ll)=u0(ll);vitw(ii,ll)=0.;buoy(ii,ll)=b0(ll);wwav(ii,ll)=0.
  pres(ii,ll)=p0(ll);shea(ii,ll)=u0z(ll)
  stab(ii,ll)=b0z(ll)
  endif  
  enddo;enddo


!  Waves according to the incident wind
  do ll=1,llm;do ii=1,iim
  if(zz(ll).ge.zh(ii))then
  uwav(ii,ll)=vitu(ii,ll)-u0(ll)
  bwav(ii,ll)=buoy(ii,ll)-b0(ll)
  pwav(ii,ll)=pres(ii,ll)-p0(ll)
  swav(ii,ll)=shea(ii,ll)-u0z(ll)
  twav(ii,ll)=stab(ii,ll)-b0z(ll)
  else
  uwav(ii,ll)=0.;wwav(ii,ll)=0.;bwav(ii,ll)=0.;pwav(ii,ll)=0.
  pwav(ii,ll)=0.;swav(ii,ll)=0.;twav(ii,ll)=0.;vitu(ii,ll)=0.
  endif;enddo;enddo
  if(lout)print *,'All fields are now on the regular grid'
print *,'strange test bwav:',minval(bwav),maxval(bwav)
print *,'strange test uwav:',minval(uwav),maxval(uwav)

! Pseudo stockes drift:
  if(lout) then
  do ll=llm,1,-1
     if(zz(ll).gt.zrid)then
     umea=0 ; do ii=1,iim; umea=umea+usto(ii,ll)/float(iim); enddo
     write(72,*)umea,zz(ll)
     endif
  enddo
  endif

!Stream Fonction
psi(:,:)=0.
do ii=1,iim;do ll=1,llm-1
psi(ii,ll+1)=psi(ii,ll)+(vitu(ii,ll)+vitu(ii,ll+1))*(zz(ll+1)-zz(ll))/2.
enddo;enddo

!  Upslope downslope assymetry:
windup=0.;window=0.
do ii=1,iim;do ll=1,llm-1
if(xx(ii).ge.-2.and.xx(ii).lt.0..and.zz(ll).le.zh(ii)*2./3.)windup=amax1(windup,sqrt(vitu(ii,ll)**2+vitw(ii,ll)**2))
if(xx(ii).le.+2.and.xx(ii).gt.0..and.zz(ll).le.zh(ii)*2./3.)window=amax1(window,sqrt(vitu(ii,ll)**2+vitw(ii,ll)**2))
enddo;enddo
print *,'Downslope Upslope assymetry:',window/windup
if(.not.lout)write(55,*)zj,window/windup

if(lout)then; filename='idl_plot.dat';open(60,file=filename)
write(60,*)ihydro;write(60,*)ishear;write(60,*)icond
write(60,*)zj;write(60,*)zdelj;write(60,*)zrid
write(60,*)zlam; write(60,*)zro;write(60,*)sld;write(60,*)zdeb
write(60,*)iim;write(60,*)llm
do ii=1,iim;write(60,*)xx(ii);enddo
do ii=1,iim;write(60,*)zh(ii);enddo
do ll=1,llm;write(60,*)real(zz(ll));enddo
do ll=1,llm;write(60,*)real(u0(ll));enddo
do ll=1,llm;write(60,*)real(b0(ll));enddo
do ll=1,llm;do ii=1,iim;write(60,*)wwav(ii,ll);enddo;enddo
do ll=1,llm;do ii=1,iim;write(60,*)uwav(ii,ll);enddo;enddo
do ll=1,llm;do ii=1,iim;write(60,*)bwav(ii,ll);enddo;enddo
do ll=1,llm;do ii=1,iim;write(60,*)pwav(ii,ll);enddo;enddo
do ll=1,llm;do ii=1,iim;write(60,*)swav(ii,ll);enddo;enddo
do ll=1,llm;do ii=1,iim;write(60,*)twav(ii,ll);enddo;enddo
do ll=1,llm;do ii=1,iim;write(60,*)psi(ii,ll);enddo;enddo
do ll=1,llm;do ii=1,iim;write(60,*)vitw(ii,ll);enddo;enddo
close(60)

!  This is the end, 
!write(*,*)'sld=',sld,' zdeb=',zdeb
!write(*,*),'Max of wind forcing:',maxval(zuh)

endif  ! End of storage

write(*,545)'End, slope=',zrid,' Ric=',zj,' D=',sld,' Inner=',zlam,' Zo=',zro,' zil=',zil,' za=',za,&
            ' Froude=',sld/sqrt(zj),' Hydro=',ihydro
545 format(a11,f5.3,a3,f5.2,a3,f4.2,a5,f5.3,a4,f6.4,a5,f5.3,a4,f6.4,a7,f5.2,a8,i2)

if(lout)print *,'End of run!'

contains

!***********************************
! A: Subroutines
!***********************************
   subroutine test_neg_int(comp,logic)
!  Test that a complex is not to near a negative integer
   implicit none
   complex, intent(in)::  comp
   logical, intent(out):: logic
   real, parameter :: eps=0.002
!  real, parameter :: eps=0.01 
   integer, parameter :: itest=100
   integer :: it
   logic=.false.
   if(aimag(comp).ge.-eps/100..and.aimag(comp).le.eps/100.)then

     do it=1,itest
        if(real(comp).gt.-float(it)-eps.and.real(comp).lt.-float(it)+eps)logic=.true.
     enddo

   endif

   end subroutine test_neg_int
end program mount_wave

!  Just as VL with outputs modifications 
subroutine reconstruction

!Prantl, Richardon number, small parameter, boundary layer depth:
use viscous_m, only: zro,zj, eps, zlam,vonk,prt
use viscous_m, only: zdel,sld,zdeb,za
use viscous_m, only: ishear,ihydro
use viscous_m, only: viscous,vis1,vis2,vis3,vis4,visf,viscousf
use viscous_m, only: hanksol,bab1,bab2,hypsol,zfunc
use nr, only: hypgeo

use shared_data

implicit none

! Internal arrays used to represent the solution:

complex, dimension(iim) :: cwvis,cwinv,cwvis1,cwvis2,cwmat,cwuni
complex, dimension(iim) :: cuvis,cuinv,cuvis1,cuvis2,cumat,cuuni
complex, dimension(iim) :: cbvis,cbinv,cbvis1,cbvis2,cbmat,cbuni
complex, dimension(iim) :: ccvis,ccinv,ccvis1,ccvis2,ccmat,ccuni
complex, dimension(iim) :: cxvis,cxinv,cxvis1,cxvis2,cxmat,cxuni
complex, dimension(iim) :: cruni,cduni  !  Rotationnal, displacement
complex, dimension(iim) :: cpvis,cpinv,cpvis1,cpvis2,cpmat,cpuni
complex, dimension(iim) :: cwvisa,cwvisb,cwvisc,cwvisf
complex, dimension(iim) :: cuvisa,cuvisb,cuvisc,cuvisf
complex, dimension(iim) :: cbvisa,cbvisb,cbvisc,cbvisf
complex, dimension(iim) :: cpvisa,cpvisb,cpvisc,cpvisf
complex, dimension(iim) :: ccvisa,ccvisb,ccvisc,ccvisf
complex, dimension(iim) :: cxvisa,cxvisb,cxvisc,cxvisf
real, dimension(3) :: pfunc
!  PARAMETERS PROVIDED BY A NAMELIST
!     integer hydro
!     real zric,zvisc,zbly,ridge,zrou,zmix
!     namelist /aymeric/iout,hydro,zric,zvisc,zbly,ridge,zrou,zmix

!   OPEN(UNIT=33,FILE='namelist.nml',ACTION = 'READ',POSITION='REWIND')
!   READ(33,NML=aymeric)
!   CLOSE(33)
!   zj=zric;zdeb=zvisc;sld=zbly;zrid=ridge;zro=zrou;zlam=zmix

cvec(:)=zh(:)*c1!;cvec(:)=0.0
call cffti1(iim,w2,ifac)   !  Needed to initialize the fft (first call)
call cfftf1(iim,cvec,w1,w2,ifac);cvec=cvec/float(iim)
!  Test of Fourier transforms
ctest(:)=zh(:)*c1!
call cfftf1(iim,ctest,w1,w2,ifac);ctest=ctest/float(iim)
call cfftb1(iim,ctest,w1,w2,ifac)

do ll=1,llm     !   Boucle sur l'altitude

  pfunc=zfunc(zz(ll))

  tiz(:)=zz(ll)/del(:)

  do jj=2,iim/2+1;lfirst=.true.
  zdel=del(jj); zth=tiz(jj);lfirst=.true.;visc=viscous(zth,vis1,lfirst)
  cwvis1(jj)=abs(xk(jj))*del(jj)*(visc(9)+ci*visc(10))
  cuvis1(jj)=visc(3)+ci*visc(4);cbvis1(jj)=(visc(7)+ci*visc(8))
  ccvis1(jj)=(visc(1)+ci*visc(2))/del(jj)
  cxvis1(jj)=(visc(5)+ci*visc(6))/del(jj)
  cpvis1(jj)=del(jj)*(visc(11)+ci*visc(12));enddo

  do jj=2,iim/2+1;lfirst=.true.
  zdel=del(jj); zth=tiz(jj);visc=viscous(zth,vis2,lfirst)
  cwvis2(jj)=abs(xk(jj))*del(jj)*(visc(9)+ci*visc(10))
  cuvis2(jj)=visc(3)+ci*visc(4);cbvis2(jj)=(visc(7)+ci*visc(8))
  ccvis2(jj)=(visc(1)+ci*visc(2))/del(jj)
  cxvis2(jj)=(visc(5)+ci*visc(6))/del(jj)
  cpvis2(jj)=del(jj)*(visc(11)+ci*visc(12));enddo

  do jj=2,iim/2+1
  cwvisa(jj)=ta1(jj)*cwvis1(jj)+ta2(jj)*cwvis2(jj)
  cuvisa(jj)=ta1(jj)*cuvis1(jj)+ta2(jj)*cuvis2(jj)
  cbvisa(jj)=ta1(jj)*cbvis1(jj)+ta2(jj)*cbvis2(jj)
  cpvisa(jj)=ta1(jj)*cpvis1(jj)+ta2(jj)*cpvis2(jj)
  ccvisa(jj)=ta1(jj)*ccvis1(jj)+ta2(jj)*ccvis2(jj)
  cxvisa(jj)=ta1(jj)*cxvis1(jj)+ta2(jj)*cxvis2(jj)
  enddo

  do jj=2,iim/2+1;lfirst=.true.
  zdel=del(jj); zth=tiz(jj);visc=viscous(zth,vis3,lfirst)
  cwvisb(jj)=abs(xk(jj))*del(jj)*(visc(9)+ci*visc(10))
  cuvisb(jj)=visc(3)+ci*visc(4);cbvisb(jj)=(visc(7)+ci*visc(8))
  ccvisb(jj)=(visc(1)+ci*visc(2))/del(jj)
  cxvisb(jj)=(visc(5)+ci*visc(6))/del(jj)
  cpvisb(jj)=del(jj)*(visc(11)+ci*visc(12));enddo

  do jj=2,iim/2+1;lfirst=.true.
  zdel=del(jj); zth=tiz(jj);visc=viscous(zth,vis4,lfirst)
  cwvisc(jj)=abs(xk(jj))*del(jj)*(visc(9)+ci*visc(10))
  cuvisc(jj)=visc(3)+ci*visc(4);cbvisc(jj)=(visc(7)+ci*visc(8))
  ccvisc(jj)=(visc(1)+ci*visc(2))/del(jj)
  cxvisc(jj)=(visc(5)+ci*visc(6))/del(jj)
  cpvisc(jj)=del(jj)*(visc(11)+ci*visc(12));enddo

! Sum up
  do jj=2,iim/2+1
  cwvis(jj)=cfb(jj)*cwvisb(jj)+cfc(jj)*cwvisc(jj)+cfa(jj)*cwvisa(jj)
  cuvis(jj)=cfb(jj)*cuvisb(jj)+cfc(jj)*cuvisc(jj)+cfa(jj)*cuvisa(jj)
  cbvis(jj)=cfb(jj)*cbvisb(jj)+cfc(jj)*cbvisc(jj)+cfa(jj)*cbvisa(jj)
  cpvis(jj)=cfb(jj)*cpvisb(jj)+cfc(jj)*cpvisc(jj)+cfa(jj)*cpvisa(jj)
  ccvis(jj)=cfb(jj)*ccvisb(jj)+cfc(jj)*ccvisc(jj)+cfa(jj)*ccvisa(jj)
  cxvis(jj)=cfb(jj)*cxvisb(jj)+cfc(jj)*cxvisc(jj)+cfa(jj)*cxvisa(jj)
  enddo
! print *,'zz(ll):',tiz(iim/4),sqrt(real(cbvis(iim/4)*conjg(cbvis(iim/4))))

!   Inviscid solution:

    do jj=2,iim/2+1
    visc=hypsol(aa(jj),bb(jj),cc,oa1(jj),oa2(jj),xk(jj),zz(ll)+za)
    cwinv(jj)=cfa(jj)*(visc(9)+ci*visc(10))
    cuinv(jj)=cfa(jj)*(visc(3)+ci*visc(4))
    cbinv(jj)=cfa(jj)*(visc(7)+ci*visc(8))
    cpinv(jj)=cfa(jj)*(visc(11)+ci*visc(12))
    ccinv(jj)=cfa(jj)*(visc(1)+ci*visc(2))
    cxinv(jj)=cfa(jj)*(visc(5)+ci*visc(6))
    enddo

! Matching solution:
    do jj=2,iim/2+1
    visc=bab1(xk(jj),c1*(zz(ll)+za))
    cwmat(jj)=oa1(jj)*cfa(jj)*(visc(9)+ci*visc(10))
    cumat(jj)=oa1(jj)*cfa(jj)*(visc(3)+ci*visc(4))
    cbmat(jj)=oa1(jj)*cfa(jj)*(visc(7)+ci*visc(8))
    cpmat(jj)=oa1(jj)*cfa(jj)*(visc(11)+ci*visc(12))
    ccmat(jj)=oa1(jj)*cfa(jj)*(visc(1)+ci*visc(2))
    cxmat(jj)=oa1(jj)*cfa(jj)*(visc(5)+ci*visc(6))
    visc=bab2(xk(jj),c1*(zz(ll)+za))
    cwmat(jj)=oa2(jj)*cfa(jj)*(visc(9)+ci*visc(10))+cwmat(jj)
    cumat(jj)=oa2(jj)*cfa(jj)*(visc(3)+ci*visc(4))+cumat(jj)
    cbmat(jj)=oa2(jj)*cfa(jj)*(visc(7)+ci*visc(8))+cbmat(jj)
    cpmat(jj)=oa2(jj)*cfa(jj)*(visc(11)+ci*visc(12))+cpmat(jj)
    ccmat(jj)=oa2(jj)*cfa(jj)*(visc(1)+ci*visc(2))+ccmat(jj)
    cxmat(jj)=oa2(jj)*cfa(jj)*(visc(5)+ci*visc(6))+cxmat(jj)
    enddo

!    cwinv=0.;cuinv=0.;cbinv=0.;cpinv=0.;ccinv=0.;cxinv=0.
!    cwmat=0.;cumat=0.;cbmat=0.;cpmat=0.;ccmat=0.;cxmat=0.

  cuinv(1)=cuvis(1);cwinv(1)=cwvis(1);cbinv(1)=cbvis(1)
  cpinv(1)=cpvis(1);ccinv(1)=ccvis(1);cxinv(1)=cxvis(1)
  cumat(1)=cuvis(1);cwmat(1)=cwvis(1);cbmat(1)=cbvis(1)
  cpmat(1)=cpvis(1);ccmat(1)=ccvis(1);cxmat(1)=cxvis(1)
!  shea(u_z): cc; vitu: cu; stab(b_z): cx; buoy: cb;  vitw: cw; pres: cp 

! Uniform approximation:
cwuni=cwvis+cwinv-cwmat
cuuni=cuvis+cuinv-cumat
cbuni=cbvis+cbinv-cbmat
cpuni=cpvis+cpinv-cpmat
ccuni=ccvis+ccinv-ccmat
cxuni=cxvis+cxinv-cxmat
!
    do ii=iim/2+2,iim
    cwuni(ii)=conjg(cwuni(iim-ii+2));cbuni(ii)=conjg(cbuni(iim-ii+2))
    cuuni(ii)=conjg(cuuni(iim-ii+2));cpuni(ii)=conjg(cpuni(iim-ii+2))
    ccuni(ii)=conjg(ccuni(iim-ii+2));cxuni(ii)=conjg(cxuni(iim-ii+2))
    enddo
  cwuni(1)=0.;cuuni(1)=0.;ccuni(1)=0.;cbuni(1)=0.;ccuni(1)=0.;cxuni(1)=0.
! Rotational
if(ihydro.eq.0.)then ; cruni(:)=ccuni(:) ; else
cruni(:)=ccuni(:)-ci*xk(:)*cwuni(:); endif
! Displacement due to the waves:
cduni=0.;if(ll.gt.2)cduni(:)=-ci*cwuni(:)/u0(ll)/xk(:)
!do jj=2,iim/2+1;cufou(jj-1,ll)=cuuni(jj);cwfou(jj-1,ll)=cwuni(jj);cpfou(jj-1,ll)=cpuni(jj);enddo


!  Particular at the surface:
cvec(:)=walt(:,ll)*c1
call cffti1(iim,w2,ifac)   !  Needed to initialize the fft (first call)
call cfftf1(iim,cvec,w1,w2,ifac)
do jj=2,iim/2+1;cwfou(jj-1,ll)=cwuni(jj)+cvec(jj)/float(iim);enddo
cvec(:)=(ualt(:,ll)-u0(ll))*c1
call cfftf1(iim,cvec,w1,w2,ifac)
do jj=2,iim/2+1;cufou(jj-1,ll)=cuuni(jj)+cvec(jj)/float(iim);enddo
cvec(:)=(palt(:,ll)-p0(ll))*c1
call cfftf1(iim,cvec,w1,w2,ifac)
do jj=2,iim/2+1;cpfou(jj-1,ll)=cpuni(jj) !+cvec(jj)/float(iim)
enddo


cuuni(1)=0. ; call cfftb1(iim,cuuni,w1,w2,ifac);uwav(:,ll)=real(cuuni(:))
cwuni(1)=0. ; call cfftb1(iim,cwuni,w1,w2,ifac);wwav(:,ll)=real(cwuni(:))
cbuni(1)=0. ; call cfftb1(iim,cbuni,w1,w2,ifac);bwav(:,ll)=real(cbuni(:))
cpuni(1)=0. ; call cfftb1(iim,cpuni,w1,w2,ifac);pwav(:,ll)=real(cpuni(:))
ccuni(1)=0. ; call cfftb1(iim,ccuni,w1,w2,ifac);swav(:,ll)=real(ccuni(:))
cxuni(1)=0. ; call cfftb1(iim,cxuni,w1,w2,ifac);twav(:,ll)=real(cxuni(:))
cduni(1)=0. ; call cfftb1(iim,cduni,w1,w2,ifac);dwav(:,ll)=real(cduni(:))

! Ajout d'une solution particulière (sur u, w, et b seulement...):
uwav(:,ll)=uwav(:,ll)+ualt(:,ll)-u0(ll)
wwav(:,ll)=wwav(:,ll)+walt(:,ll)
bwav(:,ll)=bwav(:,ll)+balt(:,ll)-b0(ll)
pwav(:,ll)=pwav(:,ll)+palt(:,ll)-p0(ll)

enddo    !   Fin boucle sur l'altitude....

end subroutine reconstruction
