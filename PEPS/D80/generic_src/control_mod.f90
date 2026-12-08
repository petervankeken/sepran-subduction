module control
implicit none
real(kind=8) :: wm(10),dm(10)
integer :: nochain,ichain,imark(10)

real(kind=8) :: UVcian(6,1001)
integer :: NUVcian
logical :: UVcian_bc

logical :: print_node=.true.

real(kind=8) rlam,dxpix,dypix
integer,parameter :: NPIXMAX=10000000
integer :: ipix(NPIXMAX),nxpix,nypix

real(kind=8) :: xgridmin,xgridmax,ygridmin,ygridmax

integer,parameter :: NTRACMAX=1000000
real(kind=8) :: coormark(2*NTRACMAX),velmark(2*NTRACMAX)
real(kind=8) :: coornewm(2*NTRACMAX),velnewm(2*NTRACMAX)
real(kind=8) :: dxtrac,dytrac
integer :: ielemmark(NTRACMAX),itracel(NTRACMAX),iitracel(NTRACMAX)
integer :: ntrac,nxtrac,nytrac

integer,parameter :: NXCYCMAX=1000
real(kind=8) :: xc(NXCYCMAX),yc(NXCYCMAX),xcmin,xcmax,ycmin,ycmax
real(kind=8) :: xmin,xmax,ymin,ymax
integer :: nx,ny

integer NUSERMAX
parameter(NUSERMAX=200)
real(kind=8) userp(2*NUSERMAX)

! parameters in brittle-viscous stress formulation along plate interface
! Arrays contain values from top down separated by depths z_tau_SZ
real(kind=8),parameter :: gas_constant=8.315_8
real(kind=8),dimension(10) :: n_SZ=1.9,E_SZ=141e3,A_SZ=2e-4,width_SZ=500,edotn_SZ,An_SZ,muprime_SZ=0.03,z_tau_SZ=40e3,V_SZ=0, &
    & r_SZ=0,m_SZ=0,f_IW19=-1
real(kind=8) :: slab_velocity_SI
logical :: GW2017=.true., rotate_stress=.true.,shearstresstest=.false. ! are we using GW formulation? 
logical :: skip_slabT,filled_slabT=.false. ! parameters to identify whether T along the line element for shear zone has been filled
integer :: ipslabT,nslabT,ishearchoice=0 ! 112 ! ishearchoice=112 is GW2017
real(kind=8),allocatable,dimension(:,:) :: slabT
real(kind=8) :: Tslab_at40,dTdztest=7.0_8
namelist / viscositylaw / n_SZ,E_SZ,V_SZ,A_SZ,r_SZ,m_SZ,width_SZ,ishearchoice,muprime_SZ,z_tau_SZ, & 
    & rotate_stress,shearstresstest,GW2017,dTdztest,f_IW19
end module control
