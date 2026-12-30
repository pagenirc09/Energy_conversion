c  x-z plane
c  larger number of particles, az is remmoved for thin jet 
c        September 7, 2002
c  Figure is rotated 90 degree cw with trimmed edges
c
c  Revised: time evolution of total kinetic energy, particle number
c           and average KE per particle inside the 3-D box
c           (same box as ken_jet_K_avg_box.py)
c
c     parameter (Nproc=10000)
      parameter (Nproc=4356)
      parameter (mxs=1285,mys=797,mzs=797)

      parameter (nptl=2500000)
      parameter (mb=nptl,mj=1900000)

      parameter (mdiag=3000)
      integer*4,parameter:: mg=mdiag*Nproc
      integer*4,parameter:: mjg=mdiag*Nproc

      integer*4 iong, lecg, ih
      integer*4 ionjg, lecjg, ih4
      integer*4 njet
      integer is
      parameter (mlpar=620000)
      parameter (mlpars=620000)
      parameter (mx1=mxs-30,nl=3)
      parameter (imax=32767)
      parameter (mxx=mxs-12,myy=mys-20,mzz=mzs-20)
      parameter (mxr1=54,   myr1=8,   mzr1=8)
      parameter (mxr=54,  myr=8,   mzr=8)
      parameter (mxq=54,  myq=8,   mzq=8)

c  ambient ions and electrons
      real*4 :: xig(mg),yig(mg),zig(mg),uig(mg),vig(mg),wig(mg)
      real*4 :: xeg(mg),yeg(mg),zeg(mg),ueg(mg),veg(mg),weg(mg)
c  jet ions and electrons
      real*4 :: xijg(mjg),yijg(mjg),zijg(mjg)
      real*4 :: uijg(mjg),vijg(mjg),wijg(mjg)
      real*4 :: xejg(mjg),yejg(mjg),zejg(mjg)
      real*4 :: uejg(mjg),vejg(mjg),wejg(mjg)

      real*4 ::
     &   c4,DT4,qi4,qe4,qmi4,qme4,vithml4,vethml4,vijet4,vejet4,
     &   vithmj4,vethmj4,refli4,refle4,rselect4,xj04,yj04,zj04,
     &   b0x4,b0y4,e0z4,
     &         dlxj4,dlyj4,dlzj4

      real*4 :: xece(mlpar), yece(mlpar), zece(mlpar),
     1          vxce(mlpar), vyce(mlpar), vzce(mlpar)
     1    ,vegm(mlpar)
      real*4 :: xeci(mlpar), yeci(mlpar), zeci(mlpar),
     1          vxci(mlpar), vyci(mlpar), vzci(mlpar)
     1    ,vigm(mlpar)
      real*4 :: zsp(mxx),zjb(mxx),zjg(mxx),zjt(mxx)
      real*4 :: xp(mlpars),yp(mlpars)

      real*4 :: ejk,ejka,gammal
c----- variables for kinetic energy time evolution --------------------
      real*4 :: ejk_jet_e, ejk_jet_i, ejk_amb_e, ejk_amb_i
      real*4 :: ejk_total, eavg, v2, gamma, me, mi, c
      real*4 :: xlmin,xlmax,ylmin,ylmax,zlmin,zlmax
      integer*4 :: njet_e, njet_i, namb_e, namb_i, n_total
c----------------------------------------------------------------------
      dimension gridr(4),gridm(4),gride(4),bnum(2),bnu1(2)
      dimension xd(3),yd(3)
      dimension sm(27),ms(27),table(64)

      dimension delzx(mxx,myy), delzy(mxx,myy),
     &          demzx(mxx,myy), demzy(mxx,myy),
     &          delyx(mxx,mzz), delyz(mxx,mzz),
     &          demyx(mxx,mzz), demyz(mxx,mzz),
     &          delxy(myy,mzz), delxz(myy,mzz),
     &          demxy(myy,mzz), demxz(myy,mzz)

      dimension elzx(mxr1,myr1), elzy(mxr1,myr1),
     &          emzx(mxr1,myr1), emzy(mxr1,myr1),
     &          elyx(mxr1,mzr1), elyz(mxr1,mzr1),
     &          emyx(mxr1,mzr1), emyz(mxr1,mzr1),
     &          elxy(myq,mzq), elxz(myq,mzq),
     &          emxy(myq,mzq), emxz(myq,mzq)

      dimension xsp(mx1),del(nl,mx1),din(nl,mx1),cha(nl,mx1),
     1          ex1(nl,mx1),ey1(nl,mx1),ez1(nl,mx1),
     1          bx1(nl,mx1),by1(nl,mx1),bz1(nl,mx1),
     1          cx1(nl,mx1),cy1(nl,mx1),cz1(nl,mx1),
     1          fxx(mx1)

      data gridr/0.10,0.75,0.300,0.625/
      data gride/0.10,0.75,0.25,0.7/,bnum/0.030,0.030/
      data gridm/0.25,0.95,0.25,0.5478/,bnu1/0.030,0.030/
      data xd/11.,12.,15./, yd/1.0,2.0,3.0/

      COMMON /VEC1/   ASH        ,EXT        ,ICTRFG     ,ILAB       ,
     +                IOFFD      ,IOFFM      ,ISX        ,ISY        ,
     +                RMN        ,RMX        ,SIDE       ,SIZE       ,
     +                XLT        ,YBT        ,ZMN        ,ZMX
      common /srfip1/ ifr    ,istp   ,irots  ,idrx ,idry,
     1                idrz   ,iupper ,iskirt ,ncla ,theta,
     2                hskirt ,chi    ,clo    ,cinc ,ispval
c------------------------------------------------------------
      character num*3,num1,num2,num3
      character step*6,step1,step2,step3,step4,step5
      character st01,st02,st03,st0*3,st*4,hyph
      character dchar1*6,dchar2*4,file1*10,file2*8
      character strpd*6
      character message2*6
      character message*29
      character message1*22
      character*1 ittmp(21)

      open(6,file='dwriteot',status='unknown',form='formatted')

c=======================================================================
c  Open file for time evolution (same columns as Python)
c=======================================================================
      open(99,file='energy_evolution.dat',status='unknown')
      write(99,10)
   10 format('# nst          Etot              Nparticles     Etot/N')

c----- 3-D box identical to ken_jet_K_avg_box.py -----------------------
      xlmin = 200.0
      xlmax = 600.0
      ylmin = 256.0
      ylmax = 506.0
      zlmin = 256.0
      zlmax = 506.0

c----- masses (change mi for pair jet / electron-ion jet) --------------
      me = 0.12
      mi = 0.12          ! 0.12 for pair jet, 0.48 for e-i jet
      c  = 1.0

c----- time-step loop (change the range as needed) ---------------------
      do ix = 1, 10
         nst = ix

         hyph = '_'
         st01 = char(int(nst/100.)+48)
         st02 = char(int((nst-int(nst/100.)*100)/10.)+48)
         st03 = char(int(nst-int(nst/10.)*10)+48)
         st0  = st01//st02//st03
         st   = hyph//st0

         write(6,*) '=============================================='
         write(6,*) 'Processing time step nst =', nst

c-------- Ambient ions -------------------------------------------------
         dchar2 = 'ions'
         file2  = dchar2//st
         open(17,file=file2,form='unformatted',status='old',err=900)
         read(17) iong
         read(17) xig(1:iong)
         read(17) yig(1:iong)
         read(17) zig(1:iong)
         read(17) uig(1:iong)
         read(17) vig(1:iong)
         read(17) wig(1:iong)
         close(17)
         write(6,*) '  ions  : iong =', iong

c-------- Ambient electrons --------------------------------------------
         dchar2 = 'lecs'
         file2  = dchar2//st
         open(18,file=file2,form='unformatted',status='old',err=900)
         read(18) lecg
         read(18) xeg(1:lecg)
         read(18) yeg(1:lecg)
         read(18) zeg(1:lecg)
         read(18) ueg(1:lecg)
         read(18) veg(1:lecg)
         read(18) weg(1:lecg)
         close(18)
         write(6,*) '  lecs  : lecg =', lecg

c-------- Jet ions -----------------------------------------------------
         dchar2 = 'ionj'
         file2  = dchar2//st
         open(19,file=file2,form='unformatted',status='old',err=900)
         read(19) ionjg
         read(19) xijg(1:ionjg)
         read(19) yijg(1:ionjg)
         read(19) zijg(1:ionjg)
         read(19) uijg(1:ionjg)
         read(19) vijg(1:ionjg)
         read(19) wijg(1:ionjg)
         close(19)
         write(6,*) '  ionj  : ionjg =', ionjg

c-------- Jet electrons ------------------------------------------------
         dchar2 = 'lecj'
         file2  = dchar2//st
         open(20,file=file2,form='unformatted',status='old',err=900)
         read(20) lecjg
         read(20) xejg(1:lecjg)
         read(20) yejg(1:lecjg)
         read(20) zejg(1:lecjg)
         read(20) uejg(1:lecjg)
         read(20) vejg(1:lecjg)
         read(20) wejg(1:lecjg)
         close(20)
         write(6,*) '  lecj  : lecjg =', lecjg

c=======================================================================
c  Kinetic energy and particle counts inside the 3-D box
c  (identical selection to ken_jet_K_avg_box.py)
c  Formula: vx = u/c ,  gamma = 1/sqrt(1-v^2) ,  KE = m*(gamma-1)
c=======================================================================

c----- Jet electrons ---------------------------------------------------
         ejk_jet_e = 0.
         njet_e    = 0
         do ih = 1, lecjg
            if (xejg(ih).gt.xlmin .and. xejg(ih).le.xlmax .and.
     &          yejg(ih).ge.ylmin .and. yejg(ih).le.ylmax .and.
     &          zejg(ih).ge.zlmin .and. zejg(ih).le.zlmax) then
               v2 = (uejg(ih)/c)**2 + (vejg(ih)/c)**2 + (wejg(ih)/c)**2
               if (v2 .lt. 1.0) then
                  gamma = 1.0 / sqrt(1.0 - v2)
                  ejk_jet_e = ejk_jet_e + me*(gamma - 1.0)
                  njet_e = njet_e + 1
               endif
            endif
         enddo

c----- Jet ions --------------------------------------------------------
         ejk_jet_i = 0.
         njet_i    = 0
         do ih = 1, ionjg
            if (xijg(ih).gt.xlmin .and. xijg(ih).le.xlmax .and.
     &          yijg(ih).ge.ylmin .and. yijg(ih).le.ylmax .and.
     &          zijg(ih).ge.zlmin .and. zijg(ih).le.zlmax) then
               v2 = (uijg(ih)/c)**2 + (vijg(ih)/c)**2 + (wijg(ih)/c)**2
               if (v2 .lt. 1.0) then
                  gamma = 1.0 / sqrt(1.0 - v2)
                  ejk_jet_i = ejk_jet_i + mi*(gamma - 1.0)
                  njet_i = njet_i + 1
               endif
            endif
         enddo

c----- Ambient electrons -----------------------------------------------
         ejk_amb_e = 0.
         namb_e    = 0
         do ih = 1, lecg
            if (xeg(ih).gt.xlmin .and. xeg(ih).le.xlmax .and.
     &          yeg(ih).ge.ylmin .and. yeg(ih).le.ylmax .and.
     &          zeg(ih).ge.zlmin .and. zeg(ih).le.zlmax) then
               v2 = (ueg(ih)/c)**2 + (veg(ih)/c)**2 + (weg(ih)/c)**2
               if (v2 .lt. 1.0) then
                  gamma = 1.0 / sqrt(1.0 - v2)
                  ejk_amb_e = ejk_amb_e + me*(gamma - 1.0)
                  namb_e = namb_e + 1
               endif
            endif
         enddo

c----- Ambient ions ----------------------------------------------------
         ejk_amb_i = 0.
         namb_i    = 0
         do ih = 1, iong
            if (xig(ih).gt.xlmin .and. xig(ih).le.xlmax .and.
     &          yig(ih).ge.ylmin .and. yig(ih).le.ylmax .and.
     &          zig(ih).ge.zlmin .and. zig(ih).le.zlmax) then
               v2 = (uig(ih)/c)**2 + (vig(ih)/c)**2 + (wig(ih)/c)**2
               if (v2 .lt. 1.0) then
                  gamma = 1.0 / sqrt(1.0 - v2)
                  ejk_amb_i = ejk_amb_i + mi*(gamma - 1.0)
                  namb_i = namb_i + 1
               endif
            endif
         enddo

c----- Totals ----------------------------------------------------------
         ejk_total = ejk_jet_e + ejk_jet_i + ejk_amb_e + ejk_amb_i
         n_total   = njet_e + njet_i + namb_e + namb_i

         if (n_total .gt. 0) then
            eavg = ejk_total / float(n_total)
         else
            eavg = 0.
         endif

c----- Screen output ---------------------------------------------------
         write(6,*) 'Box: x=(',xlmin,',',xlmax,']  y=[',ylmin,',',ylmax,
     &              ']  z=[',zlmin,',',zlmax,']'
         write(6,*) 'Jet electrons : KE =', ejk_jet_e, '   N =', njet_e
         write(6,*) 'Jet ions      : KE =', ejk_jet_i, '   N =', njet_i
         write(6,*) 'Amb electrons : KE =', ejk_amb_e, '   N =', namb_e
         write(6,*) 'Amb ions      : KE =', ejk_amb_i, '   N =', namb_i
         write(6,*) 'TOTAL         : Etot =', ejk_total,
     &              '   N =', n_total, '   Etot/N =', eavg

c----- Time-evolution file ---------------------------------------------
         write(99,20) nst, ejk_total, n_total, eavg
   20    format(i6,2x,1pe16.8,2x,i12,2x,1pe16.8)

         go to 910

  900    continue
         write(6,*) '*** Warning: missing data files for nst =', nst
         write(6,*) '    Skipping this time step'

  910    continue
      end do

      close(99)
      write(6,*) '===================================================='
      write(6,*) 'Time evolution written to energy_evolution.dat'
      write(6,*) 'Columns: nst   Etot   Nparticles   Etot/N'
      write(6,*) '3-D box same as ken_jet_K_avg_box.py'
      write(6,*) '===================================================='

      stop
      end
