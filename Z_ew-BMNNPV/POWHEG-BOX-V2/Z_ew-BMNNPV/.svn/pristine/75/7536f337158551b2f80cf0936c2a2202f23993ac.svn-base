      subroutine MSbarCTs
      implicit none
      include'pwhg_physpar.h'
      include'mathx.h'
      include'pwhg_math.h'
      include'PhysPars.h'
      include 'MSbar.h'
      real*8 mlep2
      common/leptmass/mlep2
      complex*16 MSbar_RC_sazt0,MSbar_RC_saztmz2,MSbar_RC_saatp0,MSbar_RC_delaz,MSbar_RC_delza 

      logical debugtest
      parameter(debugtest=.false.)!.true.)


      logical OSferm
      parameter(OSferm=.true.)

      integer ini
      data ini/0/
      save ini
      

      real*8   powheginput
      external powheginput
      integer dcpferm
      data dcpferm/0/
      save dcpferm
     
      integer dcpwf
      data dcpwf/1/
      save dcpwf
      
      if(debugtest) then
         MSbarscale2=exp(-1d0)*mudim2
      endif
      
      

c     check scheme and setting
c      write(*,*)'initialize and save MSbar CTs'
      if(scheme.ne.5) then
         write(*,*)'should not be here for scheme',scheme
c         stop
      endif


      
      call init_MSB0
c     HERE decide if the decoupling enters all of them
      call MSbar_sigmaazt( dcpwf*decouplflag, zero          ,MSbar_sazt0   )
      call MSbar_sigmaazt( dcpwf*decouplflag, dble(mz2)*cone,MSbar_saztmz2 )
      call MSbar_sigmaaatp(dcpwf*decouplflag, zero          ,MSbar_saatp0  ,.true.)
      call MSbar_sigmazztp(dcpwf*decouplflag, dble(mz2)*cone,MSbar_szztpmz2)
*     
      MSbar_delza =   2d0/mz2*MSbar_sazt0
      if (complexmasses) then
         MSbar_delaz= -2d0/dble(mz2)*MSbar_saztmz2+(mz2/dble(mz2)-cone)*MSbar_delza
      else
         MSbar_delaz = dble(- 2d0/mz2*MSbar_saztmz2)
      endif
      
      MSbar_delaa = - MSbar_saatp0
      if (complexmasses) then
         MSbar_delzz = - MSbar_szztpmz2
      else
         MSbar_delzz = dble(- MSbar_szztpmz2)
      endif

c     below local, if we want to decouple only the Runnning cpl.
      call MSbar_sigmaazt( decouplflag, zero          ,MSbar_RC_sazt0   )
      call MSbar_sigmaazt( decouplflag, dble(mz2)*cone,MSbar_RC_saztmz2 )
      call MSbar_sigmaaatp(decouplflag, zero          ,MSbar_RC_saatp0  ,.true.)
      
      MSbar_delze = 0.5d0*MSbar_RC_saatp0 - sw/cw * MSbar_RC_sazt0/mz2
c note that in the running of alpha, beta=/=dze (pinch for WW loop)
      MSbar_RC_delza =   2d0/mz2*MSbar_RC_sazt0
      if (complexmasses) then
         MSbar_RC_delaz= -2d0/dble(mz2)*MSbar_RC_saztmz2+(mz2/dble(mz2)-cone)*MSbar_RC_delza
      else
         MSbar_RC_delaz = dble(- 2d0/mz2*MSbar_RC_saztmz2)
      endif
c from Sirlin formula (checked for CMPMASSES)
      MSbar_delswow=sqrt(1-sw**2)*0.25d0*(MSbar_RC_delza-MSbar_RC_delaz)/sw

c     for thresholds      begin
      if(thresholdcorrs) then
         if(decouplflag.eq.1.or.decouplflag.eq.3) then
c     if(mt2.gt.MSbarscale2) then
c     ! 
c     endif
c            NO discontinuities at O(alpha) around the top mass
         endif
         if(decouplflag.eq.2.or.decouplflag.eq.3) then ! check real parte
            if(mw2_threshold_sw2.gt.MSbarscale2) then
               MSbar_delze   =MSbar_delze  -0.5d0*alsu4pi*(4*pi)/(6*pi)
               MSbar_delswow =MSbar_delswow+0.5d0*alsu4pi*(4*pi)/(6*pi)*(1d0-sw**2)/sw**2
            endif
         endif
      endif
c for thresholds      begin      
      
      if(OSferm) then           ! must be recomputed since parameter changed
         call deltazfl(qu*cone,gu(0),gu(1),zero,zero      ,2,MSbar_delzuu(0))
         call deltazfr(qu*cone,gu(0),gu(1),zero,zero      ,2,MSbar_delzuu(1))
         call deltazfl(qd*cone,gd(0),gd(1),zero,zero      ,2,MSbar_delzdd(0))
         call deltazfr(qd*cone,gd(0),gd(1),zero,zero      ,2,MSbar_delzdd(1))
         call deltazfl(qd*cone,gd(0),gd(1),zero,mt2*cone  ,2,MSbar_delzbb(0))
         call deltazfr(qd*cone,gd(0),gd(1),zero,mt2*cone  ,2,MSbar_delzbb(1))    
         call deltazfl(ql*cone,gl(0),gl(1),mlep2*cone,zero,2,MSbar_delzll(0))
         call deltazfr(ql*cone,gl(0),gl(1),mlep2*cone,zero,2,MSbar_delzll(1))
      else
         write(*,*)'not used,stop'
         stop
c     BEWARE: the QED part is OS, due to the way deltavert adds up the CTs
         call MSbar_deltazfl(dcpferm*decouplflag,qu*cone,gu(0),gu(1),zero,zero      ,MSbar_delzuu(0))
         call MSbar_deltazfr(dcpferm*decouplflag,qu*cone,gu(0),gu(1),zero,zero      ,MSbar_delzuu(1))
         call MSbar_deltazfl(dcpferm*decouplflag,qd*cone,gd(0),gd(1),zero,zero      ,MSbar_delzdd(0))
         call MSbar_deltazfr(dcpferm*decouplflag,qd*cone,gd(0),gd(1),zero,zero      ,MSbar_delzdd(1))
         call MSbar_deltazfl(dcpferm*decouplflag,qd*cone,gd(0),gd(1),zero,mt2*cone  ,MSbar_delzbb(0))
         call MSbar_deltazfr(dcpferm*decouplflag,qd*cone,gd(0),gd(1),zero,mt2*cone  ,MSbar_delzbb(1))    
         call MSbar_deltazfl(dcpferm*decouplflag,ql*cone,gl(0),gl(1),mlep2*cone,zero,MSbar_delzll(0))
         call MSbar_deltazfr(dcpferm*decouplflag,ql*cone,gl(0),gl(1),mlep2*cone,zero,MSbar_delzll(1))
      endif

c      write(*,*)'MSbarscale2',MSbarscale2
c      write(*,*)'MSbar_delswow',MSbar_delswow
c      write(*,*)'MSbar_delze  ',MSbar_delze
      
      if(debugtest) then

         write(*,*)'mw2',mw2
         write(*,*)'mz2',mz2
         write(*,*)'alpha',alpha
         write(*,*)'sw2',sw2
         write(*,*)'cw2',cw2
         
         
         write(*,*)'MSB0',MSB0
         write(*,*)'mlep2',mlep2
         write(*,*)'MSbar_delzuu(0)',MSbar_delzuu(0)
         write(*,*)'MSbar_delzuu(1)',MSbar_delzuu(1)
         write(*,*)'MSbar_delzdd(0)',MSbar_delzdd(0)
         write(*,*)'MSbar_delzdd(1)',MSbar_delzdd(1)
         write(*,*)'MSbar_delzbb(0)',MSbar_delzbb(0)
         write(*,*)'MSbar_delzbb(1)',MSbar_delzbb(1)
         write(*,*)'MSbar_delzll(0)',MSbar_delzll(0)
         write(*,*)'MSbar_delzll(1)',MSbar_delzll(1)

         write(*,*)'MSbar_delswow',MSbar_delswow
         write(*,*)'MSbar_delze  ',MSbar_delze
         write(*,*)'MSbar_delzz  ',MSbar_delzz
         write(*,*)'MSbar_delza  ',MSbar_delza
         write(*,*)'MSbar_delaz  ',MSbar_delaz
         write(*,*)'MSbar_delaa  ',MSbar_delaa  

         stop
         
      endif

      
      
      end

      subroutine init_MSB0
      implicit none
      include'mathx.h'
      include'pwhg_math.h'
      include 'MSbar.h'
      real*8 powheginput
      external powheginput
      integer ini
      data ini/0/
      save ini
      real*8 coeff
      save   coeff

      if (ini.eq.0) then
         ini=1
         coeff=powheginput("#SSdebug")
         if(coeff.le.0) then
            coeff=1d0
         else
            coeff=0d0
         endif
      endif

      
c      MSB0=-log(MSbarscale2/mudim2) ! 1-1 corresp with DeltaUV
      
      
      MSB0=-log(MSbarscale2/100d0**2)*coeff
     +     -log(100d0**2/mudim2) 
! 1-1 corresp with DeltaUV
c      write(*,*)'xxxx',-log(MSbarscale2/mudim2)
c      write(*,*)'MSB0',MSB0

c      stop
      end
      
      subroutine MSbar_sigmaazt(dcp,s,saztout)
      implicit none
      include'mathx.h'
      include'pwhg_math.h'
      include'pwhg_physpar.h'
      include 'MSbar.h'
*
      integer dcp
      complex*16 s
      complex*16 saztout
*
c.....mauro-b/f-b      
      real*8 boscoeff,fermcoeff
      common/cbosonlyfermonly/boscoeff,fermcoeff
c.....mauro-b/f-e
      complex*16 b0l,b0lq,b0hq,b0v

      b0l =MSB0
      b0lq=MSB0
      b0hq=MSB0
      b0v =MSB0

      
      if(dcp.eq.1.or.dcp.eq.3) then
         if(mt2.gt.MSbarscale2) then
            b0hq=-log(mt2/mudim2)
         endif
      endif
      if(dcp.eq.2.or.dcp.eq.3) then       ! check real parte
         if(mw2_threshold_sw2.gt.MSbarscale2) then
            b0v =-log(mw2_threshold_sw2/mudim2)
         endif
      endif
      


c.....mauro-b/f-b      
      saztout  = fermcoeff* 2.d0/3.d0*(
c.....mauro-b/f-e      
* sum over three charged leptons
     +     -ql*(gl(1)+gl(0))*( - (s+2.d0*me2*cone)*b0l +2.d0*me2*b0l )
     +     -ql*(gl(1)+gl(0))*( - (s+2.d0*mm2*cone)*b0l +2.d0*mm2*b0l )
     +     -ql*(gl(1)+gl(0))*( - (s+2.d0*mtl2*cone)*b0l+2.d0*mtl2*b0l)
* sum over quarks
     +     -3.d0*qu*(gu(1)+gu(0))*( - (s+2.d0*lmu2*cone)*b0lq
     +                                +2.d0*lmu2*b0lq )
     +     -3.d0*qd*(gd(1)+gd(0))*( - (s+2.d0*lmd2*cone)*b0lq
     +                                +2.d0*lmd2*b0lq )
     +     -3.d0*qu*(gu(1)+gu(0))*( - (s+2.d0*lmc2*cone)*b0lq
     +                                 +2.d0*lmc2*b0lq )
     +     -3.d0*qd*(gd(1)+gd(0))*( - (s+2.d0*lms2*cone)*b0lq
     +                                 +2.d0*lms2*b0lq )
     +     -3.d0*qu*(gu(1)+gu(0))*( - (s+2.d0*mt2*cone)*b0hq
     +                                 +2.d0*mt2*b0hq )
     +     -3.d0*qd*(gd(1)+gd(0))*( - (s+2.d0*lmb2*cone)*b0lq
     +                          +2.d0*lmb2*b0lq )  )
*     bosonic part
c.....mauro-b/f-b            
     +     -boscoeff*1.d0/3.d0/sw/cw*( ((9.d0*cw2+0.5d0*cone)*s
c.....mauro-b/f-e      
     +                        +(12.d0*cw2+4.d0*cone)*mw2)*b0v
     +                      -(12.d0*cw2-2.d0*cone)*mw2*b0v
     +                       )
      saztout  = - alsu4pi * saztout

      end subroutine MSbar_sigmaazt

      
      subroutine MSbar_sigmaaatp(dcp,s,saatpout,ifheavy)
      implicit none
      include'mathx.h'
      include'pwhg_math.h'
      include'pwhg_physpar.h'
      include 'MSbar.h'
*
      integer dcp
      complex*16 s
      complex*16 saatpout
      logical ifheavy
*

c.....mauro-b/f-b      
      real*8 boscoeff,fermcoeff
      common/cbosonlyfermonly/boscoeff,fermcoeff
c.....mauro-b/f-e
      complex*16 b0l,b0lq,b0hq,b0v

      b0l =MSB0
      b0lq=MSB0
      b0hq=MSB0
      b0v =MSB0
      
      if(dcp.eq.1.or.dcp.eq.3) then
         if(mt2.gt.MSbarscale2) then
            b0hq=-log(mt2/mudim2)
         endif
      endif
      if(dcp.eq.2.or.dcp.eq.3) then       ! check real parte
         if(mw2_threshold_sw2.gt.MSbarscale2) then
            b0v =-log(mw2_threshold_sw2/mudim2)
         endif
      endif
      

      
* leptons
***
c.....mauro-b/f-b            
      saatpout= 2.d0/3.d0*fermcoeff*(
c.....mauro-b/f-e            
* sum over three charged leptons
     +      2.d0*ql*ql*( (-1.d0)*b0l )
     +     +2.d0*ql*ql*( (-1.d0)*b0l )
     +     +2.d0*ql*ql*( (-1.d0)*b0l )
* sum over quarks
     +     +3.d0* 2.d0*qu*qu*( (-1.d0)*b0lq )
     +     +3.d0* 2.d0*qd*qd*( (-1.d0)*b0lq )
     +     +3.d0* 2.d0*qu*qu*( (-1.d0)*b0lq )
     +     +3.d0* 2.d0*qd*qd*( (-1.d0)*b0lq )
     +     +3.d0* 2.d0*qd*qd*( (-1.d0)*b0lq ) )
      if (ifheavy)
c.....mauro-b/f-b            
     +     saatpout = saatpout + 2d0/3d0*fermcoeff*
c.....mauro-b/f-e                  
     +    3.d0*2.d0*qu*qu*( (-1.d0)*b0hq  )
*     bosonic part
c.....mauro-b/f-b            
     +    +boscoeff*( 3.d0 * b0v)
c.....mauro-b/f-e      

      saatpout  = - alsu4pi * saatpout

      end subroutine MSbar_sigmaaatp
ccc
      subroutine MSbar_sigmazztp(dcp,s,szztpout)
      implicit none
      include'mathx.h'
      include'pwhg_math.h'
      include'pwhg_physpar.h'
      include'MSbar.h'
*     
      integer dcp
      complex*16 s
      complex*16 szztpout
*
      complex*16 b0l,b0lq,b0hq,b0v
c.....mauro-b/f-b      
      real*8 boscoeff,fermcoeff
      common/cbosonlyfermonly/boscoeff,fermcoeff
c.....mauro-b/f-e
      b0l =MSB0
      b0lq=MSB0
      b0hq=MSB0
      b0v =MSB0

      if(dcp.eq.1.or.dcp.eq.3) then
         if(mt2.gt.MSbarscale2) then
            b0hq=-log(mt2/mudim2)
         endif
      endif
      if(dcp.eq.2.or.dcp.eq.3) then       ! check real parte
         if(mw2_threshold_sw2.gt.MSbarscale2) then
            b0v =-log(mw2_threshold_sw2/mudim2)
         endif
      endif
      
***      
c.....mauro-b/f-b      
      szztpout= 2.d0/3.d0*fermcoeff*(
c.....mauro-b/f-e      
* sum over three neutrino families
     +      3.d0*(gn(1)**2+gn(0)**2)*(-b0l)
* sum over three lepton families
     +     +(gl(1)**2+gl(0)**2)*( - (1.d0)*b0l )
     +     +(gl(1)**2+gl(0)**2)*( - (1.d0)*b0l )
     +     +(gl(1)**2+gl(0)**2)*( - (1.d0)*b0l )
* sum over quarks
     +     +3.d0*( (gu(1)**2+gu(0)**2)*( - b0lq ) )
     +     +3.d0*( (gd(1)**2+gd(0)**2)*( - b0lq ) )
     +     +3.d0*( (gu(1)**2+gu(0)**2)*( - b0lq ) )
     +     +3.d0*( (gd(1)**2+gd(0)**2)*( - b0lq ) )
     +     +3.d0*( (gu(1)**2+gu(0)**2)*( - b0hq ) )
     +     +3.d0*( (gd(1)**2+gd(0)**2)*( - b0lq ) ) )
*     bosonic part
c.....mauro-b/f-b            
     +     + boscoeff*(1.d0/6.d0/sw2/cw2 * (
c.....mauro-b/f-e            
     +             + (18.d0*cw4+2.d0*cw2-0.5d0*cone)*b0v )
     +    + 1.d0/12.d0/sw2/cw2 * (
     +            +(-1.d0)*b0v ))
      szztpout  = - alsu4pi * szztpout

*
      end subroutine MSbar_sigmazztp      
c
c     NOTE that for the fermionic self-energy we include the QED in the OS scheme
c     since in deltavert we aways use the full ct (inside the CT we turn on/off qed/ew pieces)

      subroutine MSbar_deltazfl(dcp,qf,gfm,gfp,mf2,mfp2,dzflout)
* only flavour diagonal terms are considered since ckm=1 always
*
      implicit none
      include'PhysPars.h'
*
      integer dcp
      complex*16 qf,mf2,mfp2,gfm,gfp
      complex*16 dzflout
*
      complex*16 sfl,sflp,sfrp,sfsp
*
c.....mauro-b/f-b      
      real*8 boscoeff,fermcoeff
      common/cbosonlyfermonly/boscoeff,fermcoeff
c     this is purely bosonic, no need to redefine the sigmas
      if(boscoeff.le.0d0) then
         dzflout=(0d0,0d0)
         return
      endif
c.....mauro-b/f-e

      
      call MSbar_sigmafl (dcp,qf,gfm,gfp,mf2,mfp2,mf2,sfl )
      call MSbar_sigmaflp(dcp,qf,gfm,gfp,mf2,mfp2,mf2,sflp)
      call MSbar_sigmafrp(dcp,qf,gfm,gfp,mf2,mfp2,mf2,sfrp)
      call MSbar_sigmafsp(dcp,qf,gfm,gfp,mf2,mfp2,mf2,sfsp)

      if (complexmasses) then
          dzflout = - sfl - mf2*( sflp + sfrp + 2.d0*sfsp )
      else
          dzflout = dble(- sfl - mf2*( sflp + sfrp + 2.d0*sfsp ))
      endif


      
      end subroutine MSbar_deltazfl
*
* eq. (3.20) of ArXiv:0709.1075 (Denner Fortschritte) and 4.17 of
* ArXiv:0505042
*
      subroutine MSbar_deltazfr(dcp,qf,gfm,gfp,mf2,mfp2,dzfrout)
* only flavour diagonal terms are considered since ckm=1 always
*
      implicit none
      include'PhysPars.h'
*
      complex*16 qf,gfm,gfp,mf2,mfp2
      complex*16 dzfrout
*
      complex*16 sfr,sflp,sfrp,sfsp
*
      integer dcp
c.....mauro-b/f-b      
      real*8 boscoeff,fermcoeff
      common/cbosonlyfermonly/boscoeff,fermcoeff
c     this is purely bosonic, no need to redefine the sigmas
      if(boscoeff.le.0d0) then
         dzfrout=(0d0,0d0)
         return
      endif
c.....mauro-b/f-e
      
      call MSbar_sigmafr (dcp,qf,gfm,gfp,mf2,mfp2,mf2,sfr )
      call MSbar_sigmaflp(dcp,qf,gfm,gfp,mf2,mfp2,mf2,sflp)
      call MSbar_sigmafrp(dcp,qf,gfm,gfp,mf2,mfp2,mf2,sfrp)
      call MSbar_sigmafsp(dcp,qf,gfm,gfp,mf2,mfp2,mf2,sfsp)

      if (complexmasses) then
          dzfrout = - sfr - mf2*( sflp + sfrp + 2.d0*sfsp )
      else
          dzfrout = dble(- sfr - mf2*( sflp + sfrp + 2.d0*sfsp ))
      endif

      end subroutine MSbar_deltazfr
*
* generic fermion self-energies
*
* eq. (B.6) of ArXiv:0709.1075 (Denner Fortschritte)
*
c HERE WE REMOVE THE RATIONAL PARTS FOR THE WEAK PART (SINCE THEY ARE MSbar)
      subroutine MSbar_sigmafr(dcp,qf,gfm,gfp,mf2,mfp2,s,sfrout)
      implicit none
      include'mathx.h'
      include'pwhg_math.h'
      include'pwhg_physpar.h'
      include 'MSbar.h'
*
      integer dcp
      real*8 sch
      complex*16 qf,gfm,gfp,mf2,mfp2,s
      complex*16 sfrout
*
      complex*16 b1dsmfmg,b1dsmfmz,b1dsmfmh,b1dsmfpmw
*
      logical dyqedonly,dyweakonly
      common/split_ew/dyqedonly,dyweakonly
*
      
      logical noh
      common/cnoh/noh
      real*8 zz
      zz=1d0
      if(noh)zz=0d0
      
      if(abs(qf).lt.epsilon) then

          b1dsmfmg = zero

      else

          call b1reg(s*cone,mf2*cone,zero,b1dsmfmg)

      endif

! here top or W do not contribute, no issues with decoupling
      
      b1dsmfmz =-0.5d0*MSB0
      b1dsmfmh =-0.5d0*MSB0
      b1dsmfpmw=-0.5d0*MSB0

      sch= 1.d0
      if(abs(mf2).lt.1.d-30) sch= 0.d0

      if(dyqedonly) then
         sfrout  = - alsu4pi * ( qf**2 * (2.d0*b1dsmfmg + cone*sch) )
      elseif(dyweakonly) then
         sfrout  = - alsu4pi * (  
     +             + gfp**2 * (2.d0*b1dsmfmz       )
     +             + zz*0.5d0/sw2*mf2/2.d0/mw2*(b1dsmfmz + b1dsmfmh)
     +             + zz*0.5d0/sw2*sqrt(mf2)*sqrt(mf2)/mw2*b1dsmfpmw  
     +           )   
      else
         sfrout  = - alsu4pi * (  
     +               qf**2 * (2.d0*b1dsmfmg + cone*sch) 
     +             + gfp**2 * (2.d0*b1dsmfmz       )
     +             + zz*0.5d0/sw2*mf2/2.d0/mw2*(b1dsmfmz + b1dsmfmh)
     +             + zz*0.5d0/sw2*sqrt(mf2)*sqrt(mf2)/mw2*b1dsmfpmw  
     +           )
      endif

      end subroutine MSbar_sigmafr
*
* eq. (B.6) of ArXiv:0709.1075 (Denner Fortschritte)
*
      subroutine MSbar_sigmafl(dcp,qf,gfm,gfp,mf2,mfp2,s,sflout)
      implicit none
      include'mathx.h'
      include'pwhg_math.h'
      include'pwhg_physpar.h'
      include 'MSbar.h'
*
      real*8 sch
      complex*16 qf,gfm,gfp,mf2,mfp2,s
      complex*16 sflout
*
      complex*16 b1dsmfmg,b1dsmfmz,b1dsmfmh,b1dsmfpmw
*
      logical dyqedonly,dyweakonly
      common/split_ew/dyqedonly,dyweakonly
*
      integer dcp
      
      logical noh
      common/cnoh/noh
      real*8 zz,yy
      zz=1d0
      if(noh)zz=0d0
      yy=zz
      if(dble(mfp2).gt.100d0) yy=1d0


      if(dcp.ne.0)then
         write(*,*)'decoupling for fermions not needed!'
         stop
      endif
      
      if(abs(qf).lt.epsilon) then
      ! terms only multiplied by qf
          b1dsmfmg = zero

      else

          call b1reg(s*cone,mf2*cone,zero,b1dsmfmg)

      endif

      b1dsmfmz =-0.5d0*MSB0
      b1dsmfmh =-0.5d0*MSB0
      b1dsmfpmw=-0.5d0*MSB0

      sch= 1.d0
      if(abs(mf2).lt.1.d-30) sch= 0.d0

      if(dyqedonly) then
         sflout  = - alsu4pi * ( qf**2 * (2.d0*b1dsmfmg + cone*sch) )
      elseif(dyweakonly) then
         sflout  = - alsu4pi * (   
     +             + gfm**2 * (2.d0*b1dsmfmz       )
     +             + zz*0.5d0/sw2*mf2/2.d0/mw2*(b1dsmfmz + b1dsmfmh)
     +             + 0.5d0/sw2*((2.d0*cone+yy*mfp2/mw2)*b1dsmfpmw     )  
     +           )   
      else
         sflout  = - alsu4pi * (   
     +               qf**2 * (2.d0*b1dsmfmg + cone*sch) 
     +             + gfm**2 * (2.d0*b1dsmfmz       )
     +             + zz*0.5d0/sw2*mf2/2.d0/mw2*(b1dsmfmz + b1dsmfmh)
     +             + 0.5d0/sw2*((2.d0*cone+yy*mfp2/mw2)*b1dsmfpmw     )  
     +           )
      endif

      end subroutine MSbar_sigmafl
*
* generic fermion self-energies derivatives w.r.t. p^2
*
* derivative (w.r.t. p^2 (s)) of eq. (B.6) of ArXiv:0709.1075 
* (Denner Fortschritte)
*
C derivatives are UV finite: keep only the QED (OS) part      
      subroutine MSbar_sigmaflp(dcp,qf,gfm,gfp,mf2,mfp2,s,sflpout)
      implicit none
      include'mathx.h'
      include'pwhg_math.h'
      include'pwhg_physpar.h'
*
      integer dcp
      complex*16 qf,gfm,gfp,mf2,mfp2,s
      complex*16 sflpout
*
      complex*16 b1pdsmfmg,b1pdsmfmz,b1pdsmfmh,b1pdsmfpmw
*
      logical dyqedonly,dyweakonly
      common/split_ew/dyqedonly,dyweakonly
*
      logical noh
      common/cnoh/noh
      real*8 zz,yy
      zz=1d0
      if(noh)zz=0d0

      yy=zz
      if(dble(mfp2).gt.100d0) yy=1d0
      
      if (abs(qf).lt.epsilon) then
      ! terms only multiplied by qf
          b1pdsmfmg = zero
      
      else

          call b1pir(s*cone,mf2*cone,b1pdsmfmg)

      endif

      if(dcp.ne.0)then
         write(*,*)'decoupling for fermions not needed!'
         stop
      endif
      
      b1pdsmfmz =zero
      b1pdsmfmh =zero
      b1pdsmfpmw=zero

      if(dyqedonly) then
         sflpout  = - alsu4pi * ( qf**2  * (2.d0*b1pdsmfmg) )
      elseif(dyweakonly) then
         sflpout  = - alsu4pi * ( 
     +              + gfm**2 * (2.d0*b1pdsmfmz)
     +              + zz*0.5d0/sw2*mf2/2.d0/mw2*(b1pdsmfmz + b1pdsmfmh)
     +              + 0.5d0/sw2*(2.d0*cone+yy*mfp2/mw2)*b1pdsmfpmw 
     +            )
         
      else
         sflpout  = - alsu4pi * ( 
     +                qf**2  * (2.d0*b1pdsmfmg) 
     +              + gfm**2 * (2.d0*b1pdsmfmz)
     +              + zz*0.5d0/sw2*mf2/2.d0/mw2*(b1pdsmfmz + b1pdsmfmh)
     +              + 0.5d0/sw2*(2.d0*cone+yy*mfp2/mw2)*b1pdsmfpmw 
     +            )
      endif

      end subroutine MSbar_sigmaflp
*
* derivative (w.r.t. p^2 (s)) of eq. (B.7) of ArXiv:0709.1075 
* (Denner Fortschritte)
*
      subroutine MSbar_sigmafrp(dcp,qf,gfm,gfp,mf2,mfp2,s,sfrpout)
      implicit none
      include'mathx.h'
      include'pwhg_math.h'
      include'pwhg_physpar.h'
*
      integer dcp
      
      complex*16 qf,gfm,gfp,mf2,mfp2,s
      complex*16 sfrpout
*      
      complex*16 b1pdsmfmg,b1pdsmfmz,b1pdsmfmh,b1pdsmfpmw
*
      logical dyqedonly,dyweakonly
      common/split_ew/dyqedonly,dyweakonly
*
      logical noh
      common/cnoh/noh
      real*8 zz
      zz=1d0
      if(noh)zz=0d0

      
      if (abs(qf).lt.epsilon) then
      ! terms only multiplied by qf
          b1pdsmfmg = zero
      
      else

          call b1pir(s*cone,mf2*cone,b1pdsmfmg)

      endif

      if(dcp.ne.0)then
         write(*,*)'decoupling for fermions not needed!'
         stop
      endif 
      
      b1pdsmfmz =zero
      b1pdsmfmh =zero
      b1pdsmfpmw=zero

      if(dyqedonly) then
         sfrpout  = - alsu4pi * ( qf**2 * (2.d0*b1pdsmfmg) )
      elseif(dyweakonly) then
         sfrpout  = - alsu4pi * (
     +              + gfp**2 * (2.d0*b1pdsmfmz)
     +              + zz*0.5d0/sw2*mf2/2.d0/mw2*(b1pdsmfmz + b1pdsmfmh)
     +              + zz*0.5d0/sw2*mf2/mw2*b1pdsmfpmw 
     +            )
      else
         sfrpout  = - alsu4pi * (
     +                qf**2 * (2.d0*b1pdsmfmg) 
     +              + gfp**2 * (2.d0*b1pdsmfmz)
     +              + zz*0.5d0/sw2*mf2/2.d0/mw2*(b1pdsmfmz + b1pdsmfmh)
     +              + zz*0.5d0/sw2*mf2/mw2*b1pdsmfpmw 
     +            )
      endif

      end subroutine MSbar_sigmafrp
*
* derivative (w.r.t. p^2 (s)) of eq. (B.8) of ArXiv:0709.1075 
* (Denner Fortschritte)
*
      subroutine MSbar_sigmafsp(dcp,qf,gfm,gfp,mf2,mfp2,s,sfspout)
      implicit none
      include'mathx.h'
      include'pwhg_math.h'
      include'pwhg_physpar.h'
*
      integer dcp
      
      complex*16 qf,gfm,gfp,mf2,mfp2,s
      complex*16 sfspout
*
      complex*16 b0pdsmfmg,b0pdsmfmz,b0pdsmfmh,b0pdsmfpmw
*
      logical dyqedonly,dyweakonly
      common/split_ew/dyqedonly,dyweakonly
*
      logical noh
      common/cnoh/noh
      real*8 zz,yy
      zz=1d0
      if(noh)zz=0d0

      yy=zz
      if(dble(mfp2).gt.100d0) yy=1d0
      
      if (abs(qf).lt.epsilon) then
      ! terms only multiplied by qf
          b0pdsmfmg   = zero

      else

          call b0pir(s*cone,mf2*cone,b0pdsmfmg)

      endif

      if(dcp.ne.0)then
         write(*,*)'decoupling for fermions not needed!'
         stop
      endif
      
      b0pdsmfmz =zero
      b0pdsmfmh =zero
      b0pdsmfpmw=zero

      if(dyqedonly) then
         sfspout  = - alsu4pi * ( qf**2 * 4.d0*b0pdsmfmg )
      elseif(dyweakonly) then
         sfspout  = - alsu4pi * ( 
     +              + gfp*gfm * (4.d0*b0pdsmfmz)
     +              + zz*0.5d0/sw2*mf2/2.d0/mw2*(b0pdsmfmz - b0pdsmfmh)
     +              + yy*0.5d0/sw2*mfp2/mw2*b0pdsmfpmw 
     +            )
      else
         sfspout  = - alsu4pi * ( 
     +                qf**2 * 4.d0*b0pdsmfmg 
     +              + gfp*gfm * (4.d0*b0pdsmfmz)
     +              + zz*0.5d0/sw2*mf2/2.d0/mw2*(b0pdsmfmz - b0pdsmfmh)
     +              + yy*0.5d0/sw2*mfp2/mw2*b0pdsmfpmw 
     +            )
      endif

      end subroutine MSbar_sigmafsp      
ccc
      subroutine daMS_from_daOS(scale2,out)
      implicit none
      include 'pwhg_math.h'
      include 'MSbar.h'
      include 'mathx.h'
      include 'pwhg_st.h'
      include 'strongcorr.h'
      include 'pwhg_em.h'
      include 'pwhg_physpar.h'
      include 'PhysPars.h'
      real * 8 pwhg_alphas
      external pwhg_alphas
      real*8 out,scale2,locAS
      complex*16 oute,oute0,outt,outt0
      real*8 ddaae,ddaat,ddaah,ddaae2loop,ddaa,conv108
      logical includetop
      real*8 z2,z3,z5
      parameter(z2=1.64493406684822643647d0)
      parameter(z3=1.20205690315959428540d0)
      parameter(z5=1.0369277551433699263d0)
      logical PDGtest
      data PDGtest/.false./
      real*8 cc

      cc=1d0
      if(excludeHOrun) then
         cc=0d0
      endif
      
      if(PDGtest) then
         scale2=91.1876d0**2
         locAS=0.1187d0
      else
         locAS=pwhg_alphas(scale2,st_lambda5MSB,st_nlight)
      endif

      

      call part_sigmaaatp(zero   ,oute0,1)

      call part_sigmaaat( scale2*cone,oute ,1)
      ddaae=realpart((-oute/scale2)-(-oute0))
      
      ddaat=0d0
      if(scale2.gt.4d0*mt2) then
         call part_sigmaaatp(zero   ,outt0,3)
         call part_sigmaaat( scale2*cone,outt ,3)
         ddaat=realpart((-outt/scale2)-(-outt0))
      endif
      
      call dalpha_had(scale2,ddaah)
      
      ddaa=ddaae+ddaat+ddaah    ! OS value at 1-loop

               
C     EQ 10.8 PDG https://pdg.lbl.gov/2019/reviews/rpp2019-rev-standard-model.pdf
      conv108=(ph_alphaem/pi)*(100d0/27d0-1d0/6d0
     +     -7d0/4d0*log(ph_zmass**2/mw2_threshold_sw2) ! since it is related to the thresholds, in principle threated as in sw2
     +     +cc*(locAS/pi)*(   605d0/108d0-44d0*z3/9d0)
     +     +cc*(locAS/pi)**2*(976481d0/23328d0-253d0*z2/36d0
     +                    -781d0*z3/18d0+275d0*z5/27d0))

      
      out=ddaa+conv108

c     numerically agrees with pdg if mw=80.34xx, but in out case is derived from
c     sw (79.xx) so the resulting alpha differs by 0.017%
      
      if(PDGtest) then
         write(*,*)'scale2  ',scale2
         write(*,*)'AS      ',locAS
         write(*,*)'ph_zmass',ph_zmass
         write(*,*)'ph_wmass',ph_wmass
         write(*,*)'mW2 used',mw2_threshold_sw2
         write(*,*)'da      ',out
         write(*,*)'a0      ',ph_alphaem,1d0/ph_alphaem
         write(*,*)'a       ',ph_alphaem/(1-out),1d0/(ph_alphaem/(1-out))
         write(*,*)'eq10.8  ',conv108
         stop
      endif

      end
c 

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c     mauro added 2/5/2022
c     from eq.(13+1) of 9803453
      subroutine compute_alpha_coeffs
      implicit none
      include 'MSbar.h'
      real*8 z3
      integer np,nq
      real*8 b0(10),b1(10),d1(10),st(10)
      real*8 qcd_beta
      external qcd_beta
      
      z3 = 1.2020569031595942853997382d0
      alpha_pars=0d0
c                                                     <w    w<m<t  >t 
      b0=(/  3d0,  6d0, 10d0, 11d0, 12d0, 16d0, 19d0, 20d0, 20d0, 24d0/)
      b1=(/ 27d0, 54d0, 70d0, 71d0, 72d0, 88d0,115d0,116d0,116d0,132d0/)
      d1=(/  0d0,  0d0,  4d0,  5d0,  6d0, 10d0, 10d0, 11d0, 11d0, 15d0/)
      st=(/  0d0,  0d0,  2d0,  1d0,  0d0,  2d0,  2d0,  1d0,  1d0,  3d0/)
c     note qed corrs only fermionic from 2 loop onwards!

      if(decouplflag.eq.3) then ! W and T, as in Erler's paper
         np=8
         nq=5
         alpha_pars(1,1)= - b0(np)/9.d0                    !b0_1 
         alpha_pars(1,2)= - b1(np)/108.d0                          !b1_1 
         alpha_pars(1,3)= - d1(np)/9.d0                           !del1 
         alpha_pars(1,4)= alpha_pars(1,3)*(125/48.d0 - 11/72.d0*nq)              !del2 
         alpha_pars(1,5)= alpha_pars(1,3)*(10487/1728.d0 + 55*z3/18 -            !del3 
     .                  (707/864.d0 + 55*z3/54)*nq - 77/3888.d0*nq**2)!     
     .                  - 10*st(np)**2/27.d0*(11/144.d0 - z3/6)   !     
         alpha_pars(1,6)= qcd_beta(0,nq)                                  !b0_3 
         alpha_pars(1,7)= qcd_beta(1,nq)/alpha_pars(1,6)                             !c1   
         alpha_pars(1,8)= qcd_beta(2,nq)/alpha_pars(1,6)                  !c2                      
c
         np=9
         nq=5
         alpha_pars(2,1)= - b0(np)/9.d0+ 7/4.d0                    !b0_1 
         alpha_pars(2,2)= - b1(np)/108.d0                          !b1_1 
         alpha_pars(2,3)= - d1(np)/9.d0                           !del1 
         alpha_pars(2,4)= alpha_pars(2,3)*(125/48.d0 - 11/72.d0*nq)              !del2 
         alpha_pars(2,5)= alpha_pars(2,3)*(10487/1728.d0 + 55*z3/18 -            !del3 
     .                  (707/864.d0 + 55*z3/54)*nq - 77/3888.d0*nq**2)!     
     .                  - 10*st(np)**2/27.d0*(11/144.d0 - z3/6)   !     
         alpha_pars(2,6)= qcd_beta(0,nq)                                  !b0_3 
         alpha_pars(2,7)= qcd_beta(1,nq)/alpha_pars(2,6)                             !c1   
         alpha_pars(2,8)= qcd_beta(2,nq)/alpha_pars(2,6)                  !c2             
c         
         np=10
         nq=6
         alpha_pars(3,1)= - b0(np)/9.d0+ 7/4.d0                    !b0_1 
         alpha_pars(3,2)= - b1(np)/108.d0                          !b1_1 
         alpha_pars(3,3)= - d1(np)/9.d0                           !del1 
         alpha_pars(3,4)= alpha_pars(3,3)*(125/48.d0 - 11/72.d0*nq)              !del2 
         alpha_pars(3,5)= alpha_pars(3,3)*(10487/1728.d0 + 55*z3/18 -            !del3 
     .                  (707/864.d0 + 55*z3/54)*nq - 77/3888.d0*nq**2)!     
     .                  - 10*st(np)**2/27.d0*(11/144.d0 - z3/6)   !     
         alpha_pars(3,6)= qcd_beta(0,nq)                                  !b0_3 
         alpha_pars(3,7)= qcd_beta(1,nq)/alpha_pars(3,6)                             !c1   
         alpha_pars(3,8)= qcd_beta(2,nq)/alpha_pars(3,6)                  !c2    
c
      elseif(decouplflag.eq.2) then ! W

         np=10
         nq=6
         alpha_pars(1,1)= - b0(np)/9.d0                    !b0_1 
         alpha_pars(1,2)= - b1(np)/108.d0                          !b1_1 
         alpha_pars(1,3)= - d1(np)/9.d0                           !del1 
         alpha_pars(1,4)= alpha_pars(1,3)*(125/48.d0 - 11/72.d0*nq)              !del2 
         alpha_pars(1,5)= alpha_pars(1,3)*(10487/1728.d0 + 55*z3/18 -            !del3 
     .                  (707/864.d0 + 55*z3/54)*nq - 77/3888.d0*nq**2)!     
     .                  - 10*st(np)**2/27.d0*(11/144.d0 - z3/6)   !     
         alpha_pars(1,6)= qcd_beta(0,nq)                                  !b0_3 
         alpha_pars(1,7)= qcd_beta(1,nq)/alpha_pars(1,6)                             !c1   
         alpha_pars(1,8)= qcd_beta(2,nq)/alpha_pars(1,6)                  !c2             

         
         np=10
         nq=6
         alpha_pars(2,1)= - b0(np)/9.d0+ 7/4.d0                    !b0_1 
         alpha_pars(2,2)= - b1(np)/108.d0                          !b1_1 
         alpha_pars(2,3)= - d1(np)/9.d0                           !del1 
         alpha_pars(2,4)= alpha_pars(2,3)*(125/48.d0 - 11/72.d0*nq)              !del2 
         alpha_pars(2,5)= alpha_pars(2,3)*(10487/1728.d0 + 55*z3/18 -            !del3 
     .                  (707/864.d0 + 55*z3/54)*nq - 77/3888.d0*nq**2)!     
     .                  - 10*st(np)**2/27.d0*(11/144.d0 - z3/6)   !     
         alpha_pars(2,6)= qcd_beta(0,nq)                                  !b0_3 
         alpha_pars(2,7)= qcd_beta(1,nq)/alpha_pars(2,6)                             !c1   
         alpha_pars(2,8)= qcd_beta(2,nq)/alpha_pars(2,6)                  !c2    

         
      elseif(decouplflag.eq.1) then ! T

         np=9
         nq=5
         alpha_pars(1,1)= - b0(np)/9.d0+ 7/4.d0                    !b0_1 
         alpha_pars(1,2)= - b1(np)/108.d0                          !b1_1 
         alpha_pars(1,3)= - d1(np)/9.d0                           !del1 
         alpha_pars(1,4)= alpha_pars(1,3)*(125/48.d0 - 11/72.d0*nq)              !del2 
         alpha_pars(1,5)= alpha_pars(1,3)*(10487/1728.d0 + 55*z3/18 -            !del3 
     .                  (707/864.d0 + 55*z3/54)*nq - 77/3888.d0*nq**2)!     
     .                  - 10*st(np)**2/27.d0*(11/144.d0 - z3/6)   !     
         alpha_pars(1,6)= qcd_beta(0,nq)                                  !b0_3 
         alpha_pars(1,7)= qcd_beta(1,nq)/alpha_pars(1,6)                             !c1   
         alpha_pars(1,8)= qcd_beta(2,nq)/alpha_pars(1,6)                  !c2    
         
         np=10
         nq=6
         alpha_pars(2,1)= - b0(np)/9.d0+ 7/4.d0                    !b0_1 
         alpha_pars(2,2)= - b1(np)/108.d0                          !b1_1 
         alpha_pars(2,3)= - d1(np)/9.d0                           !del1 
         alpha_pars(2,4)= alpha_pars(2,3)*(125/48.d0 - 11/72.d0*nq)              !del2 
         alpha_pars(2,5)= alpha_pars(2,3)*(10487/1728.d0 + 55*z3/18 -            !del3 
     .                  (707/864.d0 + 55*z3/54)*nq - 77/3888.d0*nq**2)!     
     .                  - 10*st(np)**2/27.d0*(11/144.d0 - z3/6)   !     
         alpha_pars(2,6)= qcd_beta(0,nq)                                  !b0_3 
         alpha_pars(2,7)= qcd_beta(1,nq)/alpha_pars(2,6)                             !c1   
         alpha_pars(2,8)= qcd_beta(2,nq)/alpha_pars(2,6)                  !c2    
         
      else                      ! no decoupling
         np=10
         nq=6
         alpha_pars(1,1)= - b0(np)/9.d0+ 7/4.d0 !b0_1 
         alpha_pars(1,2)= - b1(np)/108.d0 !b1_1 
         alpha_pars(1,3)= - d1(np)/9.d0 !del1 
         alpha_pars(1,4)= alpha_pars(1,3)*(125/48.d0 - 11/72.d0*nq) !del2 
         alpha_pars(1,5)= alpha_pars(1,3)*(10487/1728.d0 + 55*z3/18 - !del3 
     .                    (707/864.d0 + 55*z3/54)*nq - 77/3888.d0*nq**2) !     
     .                    - 10*st(np)**2/27.d0*(11/144.d0 - z3/6) !     
         alpha_pars(1,6)= qcd_beta(0,nq) !b0_3 
         alpha_pars(1,7)= qcd_beta(1,nq)/alpha_pars(1,6) !c1   
         alpha_pars(1,8)= qcd_beta(2,nq)/alpha_pars(1,6)                  !c2    
         
      endif

      
      end
      
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c     mauro added 2/5/2022
      subroutine compute_lambdas
      implicit none
      include 'MSbar.h'
      real*8 ql,qu,qd,qwp,qwm,qsp,qsm
      real*8 tl,tu,td,twp,twm,tsp,tsm

      
      real*8 gammaL_l,gammaD_l,gammaU_l,gammaW_p,gammaW_m
      real*8 gammaL_r,gammaD_r,gammaU_r,gammaS_p,gammaS_m

c
c      here we use the same conventions of 0409169
c
      gammaL_l=4d0
      gammaL_r=4d0
      gammaU_l=4d0
      gammaU_r=4d0
      gammaD_l=4d0
      gammaD_r=4d0

      gammaw_p=-22d0
      gammaw_m=-22d0
      gammas_p=  1d0
      gammas_m=  1d0
      
      tl=-0.5d0
      ql=-1d0
      tu= 0.5d0
      qu=2d0/3d0
      td=-1d0/2d0
      qd=-1d0/3d0
      twp=1d0
      twm=-1d0
      tsp= 1d0/2d0
      tsm=-1d0/2d0
      
      qwp= 1d0
      qwm=-1d0
      qsp= 1d0
      qsm=-1d0

      lam1=0d0
      lam2=0d0
      lam3=0d0
      lam4=0d0
      nqsigma=0d0
      
      if(decouplflag.eq.3) then ! W and T, as in Erler's paper
         lam1(1)= (2*tu*qu+3*td*qd)/(2*qu**2+3*qd**2+2*qu**2+3*qd**2)
         lam1(2)= (2*tu*qu+3*td*qd)/(2*qu**2+3*qd**2+2*qu**2+3*qd**2)
         lam1(3)= (3*tu*qu+3*td*qd)/(3*qu**2+3*qd**2+3*qu**2+3*qd**2)

         lam2(1)= 3*gammaL_l*(lam1(1)*ql**2-tl*ql)
     +           +3*gammaL_r*(lam1(1)*ql**2)
         
         lam2(2)= 3*gammaL_l*(lam1(2)*ql**2-tl*ql)
     +           +3*gammaL_r*(lam1(2)*ql**2)
     +           +gammaw_p*(lam1(2)*qwp**2-twp*qwp)
     +           +gammaw_m*(lam1(2)*qwm**2-twm*qwm)
     +           +gammas_p*(lam1(2)*qsp**2-tsp*qsp)
     +           +gammas_m*(lam1(2)*qsm**2-tsm*qsm)
         

         lam2(3)= 3*gammaL_l*(lam1(3)*ql**2-tl*ql)
     +           +3*gammaL_r*(lam1(3)*ql**2)
     +           +gammaw_p*(lam1(3)*qwp**2-twp*qwp)
     +           +gammaw_m*(lam1(3)*qwm**2-twm*qwm)
     +           +gammas_p*(lam1(3)*qsp**2-tsp*qsp)
     +           +gammas_m*(lam1(3)*qsm**2-tsm*qsm)

         lam2=lam2/8

         lam3(1)=(3*gammaL_l*(lam1(1)*ql**2-tl*ql)*ql**2
     +           +3*gammaL_r*(lam1(1)*ql**2)*ql**2
     +         +3*2*gammaU_l*(lam1(1)*qu**2-tu*qu)*qu**2
     +         +3*2*gammaU_r*(lam1(1)*qu**2)*qu**2
     +         +3*3*gammaD_l*(lam1(1)*qd**2-td*qd)*qd**2
     +         +3*3*gammaD_r*(lam1(1)*qd**2)*qd**2)/
     +        (3*gammaL_l*ql**2  +  3*gammaL_r*ql**2
     +        +3*2*gammaU_l*qu**2+3*2*gammaU_r*qu**2
     +	      +3*3*gammaD_l*qd**2+3*3*gammaD_r*qd**2)
         
         lam3(2)=(3*gammaL_l*(lam1(2)*ql**2-tl*ql)*ql**2
     +           +3*gammaL_r*(lam1(2)*ql**2)*ql**2
     +         +3*2*gammaU_l*(lam1(2)*qu**2-tu*qu)*qu**2
     +         +3*2*gammaU_r*(lam1(2)*qu**2)*qu**2
     +         +3*3*gammaD_l*(lam1(2)*qd**2-td*qd)*qd**2
     +         +3*3*gammaD_r*(lam1(2)*qd**2)*qd**2)/
     +        (3*gammaL_l*ql**2  +  3*gammaL_r*ql**2
     +        +3*2*gammaU_l*qu**2+3*2*gammaU_r*qu**2
     +	      +3*3*gammaD_l*qd**2+3*3*gammaD_r*qd**2
     +        +gammaw_p*qwp**2+gammaw_m*qwm**2
     +        +gammas_p*qsp**2+gammas_m*qsm**2)
         
         lam3(3)=(3*gammaL_l*(lam1(3)*ql**2-tl*ql)*ql**2
     +           +3*gammaL_r*(lam1(3)*ql**2)*ql**2
     +         +3*3*gammaU_l*(lam1(3)*qu**2-tu*qu)*qu**2
     +         +3*3*gammaU_r*(lam1(3)*qu**2)*qu**2
     +         +3*3*gammaD_l*(lam1(3)*qd**2-td*qd)*qd**2
     +         +3*3*gammaD_r*(lam1(3)*qd**2)*qd**2)/
     +        (3*gammaL_l*ql**2  +  3*gammaL_r*ql**2
     +        +3*3*gammaU_l*qu**2+3*3*gammaU_r*qu**2
     +	      +3*3*gammaD_l*qd**2+3*3*gammaD_r*qd**2
     +        +gammaw_p*qwp**2+gammaw_m*qwm**2
     +        +gammas_p*qsp**2+gammas_m*qsm**2)

         lam4(1)=lam1(1)*(2*qu+3*qd)**2-(2*tu+3*td)*(2*qu+3*qd)/2d0
         lam4(2)=lam1(2)*(2*qu+3*qd)**2-(2*tu+3*td)*(2*qu+3*qd)/2d0
         lam4(3)=lam1(3)*(3*qu+3*qd)**2-(3*tu+3*td)*(3*qu+3*qd)/2d0
         
         nqsigma(1)=5d0
         nqsigma(2)=5d0
         nqsigma(3)=6d0
         
      elseif(decouplflag.eq.2) then ! W

         lam1(1)= (3*tu*qu+3*td*qd)/(3*qu**2+3*qd**2+3*qu**2+3*qd**2)
         lam1(2)= (3*tu*qu+3*td*qd)/(3*qu**2+3*qd**2+3*qu**2+3*qd**2)


         lam2(1)= 3*gammaL_l*(lam1(1)*ql**2-tl*ql)
     +           +3*gammaL_r*(lam1(1)*ql**2)
         
         lam2(2)= 3*gammaL_l*(lam1(2)*ql**2-tl*ql)
     +           +3*gammaL_r*(lam1(2)*ql**2)
     +           +gammaw_p*(lam1(2)*qwp**2-twp*qwp)
     +           +gammaw_m*(lam1(2)*qwm**2-twm*qwm)
     +           +gammas_p*(lam1(2)*qsp**2-tsp*qsp)
     +           +gammas_m*(lam1(2)*qsm**2-tsm*qsm)

         lam2=lam2/8

         lam3(1)=(3*gammaL_l*(lam1(1)*ql**2-tl*ql)*ql**2
     +           +3*gammaL_r*(lam1(1)*ql**2)*ql**2
     +         +3*3*gammaU_l*(lam1(1)*qu**2-tu*qu)*qu**2
     +         +3*3*gammaU_r*(lam1(1)*qu**2)*qu**2
     +         +3*3*gammaD_l*(lam1(1)*qd**2-td*qd)*qd**2
     +         +3*3*gammaD_r*(lam1(1)*qd**2)*qd**2)/
     +        (3*gammaL_l*ql**2  +  3*gammaL_r*ql**2
     +        +3*3*gammaU_l*qu**2+3*3*gammaU_r*qu**2
     +	      +3*3*gammaD_l*qd**2+3*3*gammaD_r*qd**2)

         
         lam3(2)=(3*gammaL_l*(lam1(2)*ql**2-tl*ql)*ql**2
     +           +3*gammaL_r*(lam1(2)*ql**2)*ql**2
     +         +3*3*gammaU_l*(lam1(2)*qu**2-tu*qu)*qu**2
     +         +3*3*gammaU_r*(lam1(2)*qu**2)*qu**2
     +         +3*3*gammaD_l*(lam1(2)*qd**2-td*qd)*qd**2
     +         +3*3*gammaD_r*(lam1(2)*qd**2)*qd**2)/
     +        (3*gammaL_l*ql**2  +  3*gammaL_r*ql**2
     +        +3*3*gammaU_l*qu**2+3*3*gammaU_r*qu**2
     +	      +3*3*gammaD_l*qd**2+3*3*gammaD_r*qd**2
     +        +gammaw_p*qwp**2+gammaw_m*qwm**2
     +        +gammas_p*qsp**2+gammas_m*qsm**2)

         lam4(1)=lam1(1)*(3*qu+3*qd)**2-(3*tu+3*td)*(3*qu+3*qd)/2d0
         lam4(2)=lam1(2)*(3*qu+3*qd)**2-(3*tu+3*td)*(3*qu+3*qd)/2d0

         nqsigma(1)=6d0
         nqsigma(2)=6d0
         
      elseif(decouplflag.eq.1) then ! T

         lam1(1)= (2*tu*qu+3*td*qd)/(2*qu**2+3*qd**2+2*qu**2+3*qd**2)
         lam1(2)= (3*tu*qu+3*td*qd)/(3*qu**2+3*qd**2+3*qu**2+3*qd**2)

         lam2(1)= 3*gammaL_l*(lam1(1)*ql**2-tl*ql)
     +           +3*gammaL_r*(lam1(1)*ql**2)
     +             +gammaw_p*(lam1(1)*qwp**2-twp*qwp)
     +             +gammaw_m*(lam1(1)*qwm**2-twm*qwm)
     +             +gammas_p*(lam1(1)*qsp**2-tsp*qsp)
     +             +gammas_m*(lam1(1)*qsm**2-tsm*qsm)
         
         lam2(2)= 3*gammaL_l*(lam1(2)*ql**2-tl*ql)
     +           +3*gammaL_r*(lam1(2)*ql**2)
     +           +gammaw_p*(lam1(2)*qwp**2-twp*qwp)
     +           +gammaw_m*(lam1(2)*qwm**2-twm*qwm)
     +           +gammas_p*(lam1(2)*qsp**2-tsp*qsp)
     +           +gammas_m*(lam1(2)*qsm**2-tsm*qsm)

         lam2=lam2/8


         lam3(1)=(3*gammaL_l*(lam1(1)*ql**2-tl*ql)*ql**2
     +           +3*gammaL_r*(lam1(1)*ql**2)*ql**2
     +         +3*2*gammaU_l*(lam1(1)*qu**2-tu*qu)*qu**2
     +         +3*2*gammaU_r*(lam1(1)*qu**2)*qu**2
     +         +3*3*gammaD_l*(lam1(1)*qd**2-td*qd)*qd**2
     +         +3*3*gammaD_r*(lam1(1)*qd**2)*qd**2)/
     +        (3*gammaL_l*ql**2  +  3*gammaL_r*ql**2
     +        +3*2*gammaU_l*qu**2+3*2*gammaU_r*qu**2
     +	      +3*3*gammaD_l*qd**2+3*3*gammaD_r*qd**2
     +        +gammaw_p*qwp**2+gammaw_m*qwm**2
     +        +gammas_p*qsp**2+gammas_m*qsm**2)
         
         lam3(2)=(3*gammaL_l*(lam1(2)*ql**2-tl*ql)*ql**2
     +           +3*gammaL_r*(lam1(2)*ql**2)*ql**2
     +         +3*3*gammaU_l*(lam1(2)*qu**2-tu*qu)*qu**2
     +         +3*3*gammaU_r*(lam1(2)*qu**2)*qu**2
     +         +3*3*gammaD_l*(lam1(2)*qd**2-td*qd)*qd**2
     +         +3*3*gammaD_r*(lam1(2)*qd**2)*qd**2)/
     +        (3*gammaL_l*ql**2  +  3*gammaL_r*ql**2
     +        +3*3*gammaU_l*qu**2+3*3*gammaU_r*qu**2
     +	      +3*3*gammaD_l*qd**2+3*3*gammaD_r*qd**2
     +        +gammaw_p*qwp**2+gammaw_m*qwm**2
     +        +gammas_p*qsp**2+gammas_m*qsm**2)

         lam4(1)=lam1(1)*(2*qu+3*qd)**2-(2*tu+3*td)*(2*qu+3*qd)/2d0
         lam4(2)=lam1(2)*(3*qu+3*qd)**2-(3*tu+3*td)*(3*qu+3*qd)/2d0

         nqsigma(1)=5d0
         nqsigma(2)=6d0
         
      else                          ! NO decoupling at all

         lam1(1)= (3*tu*qu+3*td*qd)/(3*qu**2+3*qd**2+3*qu**2+3*qd**2)

         lam2(1)= 3*gammaL_l*(lam1(1)*ql**2-tl*ql)
     +           +3*gammaL_r*(lam1(1)*ql**2)
     +           +gammaw_p*(lam1(1)*qwp**2-twp*qwp)
     +           +gammaw_m*(lam1(1)*qwm**2-twm*qwm)
     +           +gammas_p*(lam1(1)*qsp**2-tsp*qsp)
     +           +gammas_m*(lam1(1)*qsm**2-tsm*qsm)

         lam2=lam2/8
         
         lam3(1)=(3*gammaL_l*(lam1(1)*ql**2-tl*ql)*ql**2
     +           +3*gammaL_r*(lam1(1)*ql**2)*ql**2
     +         +3*3*gammaU_l*(lam1(1)*qu**2-tu*qu)*qu**2
     +         +3*3*gammaU_r*(lam1(1)*qu**2)*qu**2
     +         +3*3*gammaD_l*(lam1(1)*qd**2-td*qd)*qd**2
     +         +3*3*gammaD_r*(lam1(1)*qd**2)*qd**2)/
     +        (3*gammaL_l*ql**2  +  3*gammaL_r*ql**2
     +        +3*3*gammaU_l*qu**2+3*3*gammaU_r*qu**2
     +	      +3*3*gammaD_l*qd**2+3*3*gammaD_r*qd**2
     +        +gammaw_p*qwp**2+gammaw_m*qwm**2
     +        +gammas_p*qsp**2+gammas_m*qsm**2)

         lam4(1)=lam1(1)*(3*qu+3*qd)**2-(3*tu+3*td)*(3*qu+3*qd)/2d0

         nqsigma(1)=6d0
         
      endif

      if(excludeHOrun) then
         lam3=0d0
         lam4=0d0
      endif

c     for debug
c      write(*,*)'lam1',lam1
c      write(*,*)'lam2',lam2
c      write(*,*)'lam3',lam3
c      write(*,*)'lam4',lam4
c      stop

      
      end
cccc
      function qcd_beta(order,nq)
      implicit none
      integer nq,order
      real*8 qcd_beta
      real*8 z3
      save z3
      integer ini
      data ini/0/
      save ini

      if(ini.eq.0) then
         ini=1
         z3 = 1.2020569031595942853997382d0
      endif
         
      if(order.eq.0) then
         qcd_beta = (11d0 - 2d0/3.d0*nq)/4d0
      elseif(order.eq.1) then
         qcd_beta = (102d0 - 38d0/3.d0*nq)/16d0
      elseif(order.eq.2) then
         qcd_beta = (2857d0/2.d0 - 5033d0/18.d0*nq
     +              + 325d0/54.d0*nq**2)/64d0
      elseif(order.eq.3) then
         qcd_beta = (  149753d0/  6.d0 +       3564d0*z3 
     .       -  (1078361d0/162.d0 + 6508d0/27.d0*z3)*nq 
     .       +  (  50065d0/162.d0 + 6472d0/81.d0*z3)*nq**2 
     .       +      1093d0/729.d0                    *nq**3)/256d0
      else
         write(*,*)'order not implemented',order
         stop
      endif
      end

cccccccccccccccccccccccccccccccccc
c     pars include the coefficients in front of the relevant logs
      function MSbar_alpha_step(amu02,pars,asmu02,mu02,mu2)
      implicit none
      include 'MSbar.h'
      include 'pwhg_math.h'
      real*8 MSbar_alpha_step
      real*8 amu02,pars(8),asmu02,mu02,mu2
      real*8 l,x,y
      real*8   powheginput
      external powheginput
      integer ini
      data ini/0/
      save ini
      real*8 coeffas,coeffas2
      save   coeffas,coeffas2
      real*8 evolve
      real*8 aas0,aa0
      real*8 as0eff

      
      if(ini.eq.0) then
         ini=1
         coeffas =1d0
         coeffas2=1d0
         if(powheginput("#OFFas_aMS").gt.0d0) then
            coeffas=0d0
            coeffas2=0d0
         endif
         if(powheginput("#OFFas2_aMS").gt.0d0) then
            coeffas2=0d0
         endif
      endif

      aa0=amu02/pi
      l = log(mu2/mu02)
      evolve=pars(1)*l

      if(.not.excludeHOrun) then
         aas0   = asmu02/pi
         x      = aas0*pars(6)*l
         y      = log(1d0 + x)
         as0eff = aas0/(1 + x)

c         write(*,*)'aas0*pars(6)*l',aas0,pars(6),l,aas0*pars(6)*l
         if(y.ge.2d0) then
            write(*,*)'might be that the approx in hep-ph/9803453 fails'
            stop
         endif
         
         evolve=evolve+
     +          pars(2)/pars(1)*log(1 + aa0*pars(1)*l)
     +        + pars(3)/pars(6)*y
     +        + coeffas *as0eff/pars(6)*(pars(4)*x
     +                               + pars(3)*pars(7)*(y - x))
     +        + coeffas2*as0eff**2/pars(6)
     +        * ((pars(5) - pars(4)*pars(7))*x
     +            + pars(4)*pars(7)*y - pars(3)*(pars(7)*y)**2/2
     +            + ( pars(5) - pars(4)*pars(7)
     +            + pars(3)*(pars(7)**2 - pars(8)))*x**2/2)    

      endif

c      write(*,*)'aas0,x,y,as0eff,coeffas,coeffas2,evolve',aas0,x,y,as0eff,coeffas,coeffas2,evolve
      
      MSbar_alpha_step=pi*1d0/(1d0/aa0+evolve)
      

      end
ccccccccccccccccc

c     pars include the coefficients in front of the relevant logs
      function MSbar_alpha_back(amu02,pars,mu02,mu2) ! mu2< mu02 aEW increases
      implicit none
      include 'MSbar.h'
      real*8 MSbar_alpha_back
      real*8 amu02,pars(8),mu02,mu2
      real*8 MSbar_alpha_step
      external MSbar_alpha_step

      real*8 a1,a2,am,fm,f1,f2
      real*8 asmuini
      integer i1

      include 'pwhg_math.h'
      real*8 aa0,l,evolve

      if(abs(mu02/mu2-1d0).lt.tolerance) then
         MSbar_alpha_back=amu02
         return
      endif

cccccccccccc
cc     solo per il test NLO
c      aa0=amu02/pi
c      l = log(mu2/mu02)
c      evolve=pars(1)*l
c      MSbar_alpha_back=pi*1d0/(1d0/aa0+evolve)
c      return
cccccccccccc      


      
      call MSbar_as(mu2,asmuini)
      a1=1d-5
      a2=amu02          !amu02,pars,asmu02,mu02,mu2
      f1=amu02-MSbar_alpha_step(a1,pars,asmuini,mu2,mu02) 
      f2=amu02-MSbar_alpha_step(a2,pars,asmuini,mu2,mu02)


      if(f1*f2.gt.0d0) then
         write(*,*)'something bad happened in backwardevolveas',sqrt(mu2),sqrt(mu02)
         write(*,*) a1,f1
         write(*,*) a2,f2
         
         stop
      endif
      do i1=1,maxitermin
         am=(a1+a2)/2d0
         if(abs(am/a1-1d0).lt.tolerance) then
            MSbar_alpha_back=am
            return
         endif
         if(abs(am/a2-1d0).lt.tolerance) then
            MSbar_alpha_back=am
            return
         endif
         fm=amu02-MSbar_alpha_step(am,pars,asmuini,mu2,mu02)
         if(abs(fm).lt.tolerance) then
            MSbar_alpha_back=am
            return
         endif
         if(fm*f1.lt.0d0) then
            a1=a1
            a2=am
            f2=amu02-MSbar_alpha_step(a2,pars,asmuini,mu2,mu02)
         elseif(fm*f2.lt.0d0) then
            a1=am
            a2=a2
            f1=amu02-MSbar_alpha_step(a1,pars,asmuini,mu2,mu02)
         else
            write(*,*)'something bad in back alpha 1'
            stop
         endif
      enddo

      write(*,*)'something bad in back alpha 2, a1,am,a2',a1,am,a2
      stop
      
      end
      
ccccccccccccccccc

      function MSbar_as_step(nq,mu02,mu2,asm02)
      implicit none
      include 'pwhg_math.h'
      include 'MSbar.h'
      real*8 mu02,mu2,asm02,MSbar_as_step
      real*8 b0,a0,b1,b2,b3,ab1,ab2,x
      real*8 qcd_beta
      external qcd_beta
      integer nq

      logical pwgtest
      parameter(pwgtest=.false.)!.true.)
      real*8 ccc
      integer ini
      data ini/0/
      save ini,ccc

      if(ini.eq.0) then
         ini=1
         ccc=1d0
         if(pwgtest) ccc=0d0
      endif
      
      b0 = qcd_beta(0,nq)      
      a0 = asm02/pi
      x = a0*b0*log(mu2/mu02)

      if(excludeHOrun) then
         MSbar_as_step = asm02/(1 + x )
      else
         b1 = qcd_beta(1,nq)/b0
         b2 = qcd_beta(2,nq)/b0
         b3 = qcd_beta(3,nq)/b0
         ab1 = a0*b1
         ab2 = a0**2*(b2 - b1**2)
         MSbar_as_step = asm02/(1 + x 
     1        + ab1*log(1 + x + ab1*log(1 + x 
     2        + ab1*log(1 + x)) + ccc*x*ab2/(1 + x))
     3        + ccc*ab2*(1 - 1/(1 + x + ab1*log(1 + x)))
     4        + ccc*a0**3*(b3/2 - b1*b2 + b1**3/2)*(1 - 1/(1 + x)**2))
      endif
         
      end      
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine MSbar_as(mu2,out )
      implicit none
      include 'PhysPars.h'
      include 'MSbar.h'
      include 'pwhg_st.h'
      include 'strongcorr.h'
      include 'pwhg_math.h'
      real * 8 pwhg_alphas
      external pwhg_alphas
      integer ini
      data ini/0/
      save ini
      real*8 local_eps
      parameter(local_eps=0.5d-8)
      real*8 mu2,out
      real*8 tinygap
      save tinygap

      integer i1,muf2interval ! 1=sx,2=dx(only threshold is mt, mu0 ALWAYS MZ!
      
      integer nintervals,nth
      real*8 threshold_posi_sx,threshold_posi_dx
      common/MSalpha_for_as/nintervals,nth,threshold_posi_sx(2),threshold_posi_dx(2)

      real*8   MSbar_as_step
      external MSbar_as_step
      
      real*8 coeff
      save coeff
      integer as_nth,nnqq(2)
      real*8 as_at_th_sx,as_at_th_dx
      real*8 mu02,as0,posi_as_th_sx,posi_as_th_dx,as_at_a_SXthresholds(3),as_at_a_DXthresholds(3)
      save as_nth,nnqq
      save as_at_th_sx,as_at_th_dx
      save mu02,as0,posi_as_th_sx,posi_as_th_dx,as_at_a_SXthresholds,as_at_a_DXthresholds

      real*8 matchcoeff(2),z3
      save   matchcoeff
      
      if(excludeHOrun) then                 ! this alphas enters only in HO corrs to alphaMS and sw2MS
         out=0d0
         return
      endif

      
      if(ini.eq.0) then
         ini=1
         z3 = 1.2020569031595942853997382d0
         matchcoeff=0d0
         matchcoeff(1)=11d0/72.d0
         matchcoeff(2)=- 82043d0/27648.d0*z3
     +        + 564731d0/124416.d0 - 2633d0/31104.d0*5
c     alphaS ALWAYS starts at mz2, take it from pwhg!



         mu02=ph_zmass**2
         
         as0 = pwhg_alphas(mu02,st_lambda5MSB,st_nlight)

c     TOGLI: QUESTO SOLO NEL TEST PUNTUALE PER ERLER
c         mu02=1600d0
c         as0=0.13486201607502030d0
c         
         
         nnqq=-10000



         
         if(decouplflag.eq.3.or.decouplflag.eq.1) then
            as_nth=1
            nnqq=(/5,6/)        ! nth+1!!!
            if(decouplflag.eq.1) then
               posi_as_th_sx=threshold_posi_sx(1)
               posi_as_th_dx=threshold_posi_dx(1)


               call backwardevolveas(minmass2,alphasmin,mu02,as0,nnqq(1))               
              
               
               as_at_a_SXthresholds(1)=MSbar_as_step(nnqq(1),minmass2,
     +                                posi_as_th_sx,alphasmin)
               as_at_a_DXthresholds(1)=as_at_a_SXthresholds(1)
               if(.not.excludeHOrun) then ! matching corrections (are HO anly)
                  as_at_a_DXthresholds(1)=as_at_a_DXthresholds(1)/(
     +                 1d0
     +                 + matchcoeff(1)*(as_at_a_DXthresholds(1)/pi)**2
     +                 + matchcoeff(2)*(as_at_a_DXthresholds(1)/pi)**3)
               endif
               as_at_th_sx=as_at_a_SXthresholds(1)
               as_at_th_dx=as_at_a_DXthresholds(1)
c     find as at mllmin

            else
               posi_as_th_sx=threshold_posi_sx(2)
               posi_as_th_dx=threshold_posi_dx(2)
               call backwardevolveas(minmass2,alphasmin,mu02,as0,nnqq(1))

c     find as at mw               
               as_at_a_SXthresholds(1)=MSbar_as_step(nnqq(1),minmass2,
     +                                 threshold_posi_sx(1),alphasmin)
               as_at_a_DXthresholds(1)=as_at_a_SXthresholds(1)

               
               as_at_a_SXthresholds(2)=MSbar_as_step(nnqq(1),minmass2,
     +                                threshold_posi_sx(2),alphasmin)
               

               as_at_a_DXthresholds(2)=as_at_a_SXthresholds(2)
               if(.not.excludeHOrun) then ! matching corrections
                  as_at_a_DXthresholds(2)=as_at_a_DXthresholds(2)/(
     +                 1d0
     +                 + matchcoeff(1)*(as_at_a_DXthresholds(2)/pi)**2
     +                 + matchcoeff(2)*(as_at_a_DXthresholds(2)/pi)**3)
               endif
               as_at_th_sx=as_at_a_SXthresholds(2)
               as_at_th_dx=as_at_a_DXthresholds(2)
            endif
         elseif(decouplflag.eq.2.or.decouplflag.eq.0) then
            as_nth=0
            nnqq(1)=6           ! nth+1!!!
            call backwardevolveas(minmass2,alphasmin,mu02,as0,nnqq(1))
            if(decouplflag.eq.2) then
c     find as at mw
               as_at_a_SXthresholds(1)=MSbar_as_step(nnqq(1),minmass2,
     +                                   threshold_posi_sx(1),alphasmin)
               as_at_a_DXthresholds(1)=as_at_a_SXthresholds(1)

            endif
            
         else
            write(*,*)'somthing wron in dcpl opts'
            stop
         endif
            
         
         write(*,*)'!=!!=!!=!!=!!=!!=!!=!!=!!=!!=!!=!!=!'
         write(*,*)'as in HO corrs to a and sw2 run. taken from powheg'
         write(*,*) sqrt(mu02),as0

         write(*,*)'as_at_th_sx,as_at_th_dx',as_at_th_sx,as_at_th_dx,as_at_th_dx-as_at_th_sx,as_at_th_dx/as_at_th_sx-1d0
         
         write(*,*)'!=!!=!!=!!=!!=!!=!!=!!=!!=!!=!!=!!=!'
         
         tinygap=0d0
         if(thresholdcorrs) then
            tinygap=1d-8       ! educated guess
         endif

      endif

c     check if the scale is at some 'known' point ! note that eps=1/2 gap, so the identification should be ok
      if(abs(mu2-mu02).lt.local_eps) then
         out=as0
         return
      endif
      do i1=1,nth
         if(abs(mu2-threshold_posi_sx(i1)).lt.local_eps) then
            out=as_at_a_SXthresholds(i1)
            return
         endif
         if(abs(mu2-threshold_posi_dx(i1)).lt.local_eps) then
            out=as_at_a_DXthresholds(i1)
            return
         endif
      enddo
      if(abs(mu2-minmass2).lt.local_eps) then
         out=alphasmin
         return
      endif

      
      if(as_nth.eq.0) then      ! no thresholds, just compute and exit
         out=MSbar_as_step(nnqq(1),minmass2,mu2,alphasmin)
         return
      else ! note: here mu0=mz, so the possible cases are just 2 ! note that is smooth in mw, so I can take minmass2
         if(mu2.le.posi_as_th_sx) then
            out=MSbar_as_step(nnqq(1),minmass2,mu2,alphasmin)
            return
         else
            out=MSbar_as_step(nnqq(2),posi_as_th_dx,mu2,as_at_th_dx)
            return
         endif
      endif

      write(*,*)'something went wrong in HO alphas...'
      stop
      end
      

c 
      subroutine V2_MSbar_alpha(scale2fin,alphafin)
      implicit none
      include 'MSbar.h'
      include 'pwhg_em.h'
      include 'pwhg_math.h'
      include 'PhysPars.h'
      include 'pwhg_physpar.h'
      real*8 powheginput
      external powheginput
      real*8 scale2fin,alphafin ! in,in,in,OUT
      integer ini
      data ini/0/
      save ini
      real*8 a4pi


      real*8 local_eps
      parameter(local_eps=0.5d-8)
      
      integer mu02interval      ! 1=sx,2=center,3=dx (
      save mu02interval

      real*8 tinygap
      save tinygap

      integer i1,muf2interval
      
      integer nintervals,nth
      real*8 threshold_posi_sx,threshold_posi_dx
      common/MSalpha_for_as/nintervals,nth,threshold_posi_sx(2),threshold_posi_dx(2)
      save /MSalpha_for_as/
      
c     alpha at threshold used also in sw2 for the threshold singularity: declaration shifted to a common
      real*8 asmu02,as,asminmass2
      
      real*8 coeff
      save   coeff

      real*8 match0,match1,match2,z3
      save match0,match1,match2,z3

      real*8   MSbar_alpha_step
      external MSbar_alpha_step

      real*8   MSbar_alpha_back
      external MSbar_alpha_back

      real*8   jump_a_top_fwd,jump_a_top_bck
      external jump_a_top_fwd,jump_a_top_bck
      
      real*8 pippo,pluto
      
      if(ini.eq.0) then
         ini=1
         tinygap=0d0
         coeff=0d0
         if(thresholdcorrs) then
            tinygap=1d-8       ! educated guess
            coeff=1d0
         endif



         
         call compute_alpha_coeffs ! LOG coefficients
c     top quark matching coefficients (a^2,aas,aas^2)
         z3 = 1.2020569031595942853997382d0
         match0=15d0/ 4.d0
         match1=13d0/12.d0
         match2=655d0*z3/144d0 - 3847d0/864d0 + 6*361d0/1296d0
     +        + 2.75d0*295d0/1296d0 
         if(excludeHOrun) then
            match0=0d0
            match1=0d0
            match2=0d0
         endif

         
c     initialize thresholds and related intervals
         if(decouplflag.eq.3) then
            nintervals=3
            nth=nintervals-1
            threshold_posi_sx(1)=mw2_threshold_sw2-tinygap
            threshold_posi_sx(2)=mt2              -tinygap
            threshold_posi_dx(1)=mw2_threshold_sw2+tinygap
            threshold_posi_dx(2)=mt2              +tinygap
c     compute value at threshold (sx and dx might differ because of threshold corrs)

            if(MSbarmu02.le.threshold_posi_sx(1)) then ! only evolves from SX to DX!
               mu02interval=1
               alphamin=MSbar_alpha_back(MSbar_alpha_mu02,alpha_pars(1,:),MSbarmu02,minmass2)
               call MSbar_as( minmass2,asminmass2)
               alpha_th_sx(1)= MSbar_alpha_step(alphamin ,alpha_pars(1,:),asminmass2,MINMASS2           ,threshold_posi_sx(1))
               alpha_th_dx(1)=alpha_th_sx(1)/(1d0+coeff*alpha_th_sx(1)/6d0/pi) ! should be _dx, but it is a O(a^2) difference
               call MSbar_as(  threshold_posi_dx(1),as)
               alpha_th_sx(2)= MSbar_alpha_step(alpha_th_dx(1)  ,alpha_pars(2,:),as,threshold_posi_dx(1),threshold_posi_sx(2))
c     which scale to use in as or a for the matching (sx/dx) is irrelevant: a(mt>) -a(mt<)=O(a^2)
c     as(mt>) -as(mt<)=O(as^3) and these orders are beyond accuracy
               call MSbar_as(   threshold_posi_dx(2),as) ! DX FOR TUNED COMPARISON


               
               alpha_th_dx(2)= jump_a_top_fwd(coeff,match0,match1,match2,as,alpha_th_sx(2))
c     evolve to kinematic min (mackward a0->amin

               
            elseif( MSbarmu02.gt.threshold_posi_dx(1).and.
     +              MSbarmu02.le.threshold_posi_sx(2)) then
               mu02interval=2
               call MSbar_as(        MSbarmu02,asmu02)
c     here we have to evolve backward to MW!
               alpha_th_dx(1)= MSbar_alpha_back(MSbar_alpha_mu02,alpha_pars(2,:),MSbarmu02           ,threshold_posi_dx(1))

               alpha_th_sx(1)=alpha_th_dx(1)/(1d0-coeff*alpha_th_dx(1)/6d0/pi)
               alphamin=MSbar_alpha_back(alpha_th_sx(1),alpha_pars(1,:),threshold_posi_sx(1),minmass2)
               
               call MSbar_as(threshold_posi_dx(1),as)
               alpha_th_sx(2)= MSbar_alpha_step(alpha_th_dx(1),alpha_pars(2,:),as,threshold_posi_dx(1),threshold_posi_sx(2))
c     which scale to use in as or a for the matching (sx/dx) is irrelevant: a(mt>) -a(mt<)=O(a^2)
c     as(mt>) -as(mt<)=O(as^3) and these orders are beyond accuracy
               call MSbar_as(   threshold_posi_dx(2),as) ! DX FOR TUNED COMPARISON
               
               alpha_th_dx(2)= jump_a_top_fwd(coeff,match0,match1,match2,as,alpha_th_sx(2))

            elseif(MSbarmu02.gt.threshold_posi_dx(2)) then ! here always evolve backward!
               mu02interval=3

               alpha_th_dx(2)= MSbar_alpha_back(MSbar_alpha_mu02,alpha_pars(3,:),MSbarmu02           ,threshold_posi_dx(2))
c     which scale to use in as or a for the matching (sx/dx) is irrelevant: a(mt>) -a(mt<)=O(a^2)
c     as(mt>) -as(mt<)=O(as^3) and these orders are beyond accuracy
               call MSbar_as(   threshold_posi_dx(2),as) ! DX FOR TUNED COMPARISON ! TEST

               alpha_th_sx(2)= jump_a_top_bck(coeff,match0,match1,match2,as,alpha_th_dx(2))
               
               alpha_th_dx(1)= MSbar_alpha_back(alpha_th_sx(2)  ,alpha_pars(2,:),threshold_posi_sx(2),threshold_posi_dx(1))
               alpha_th_sx(1)=alpha_th_dx(1)/(1d0-coeff*alpha_th_dx(1)/6d0/pi)
               alphamin=MSbar_alpha_back(alpha_th_sx(1),alpha_pars(1,:),threshold_posi_sx(1),minmass2)
            endif
         elseif(decouplflag.eq.2) then
            nintervals=2
            nth=nintervals-1
            threshold_posi_sx(1)=mw2_threshold_sw2-tinygap
            threshold_posi_dx(1)=mw2_threshold_sw2+tinygap

            if(MSbarmu02.le.threshold_posi_sx(1)) then ! evolve from sx to dx!
               mu02interval=1
               alphamin=MSbar_alpha_back(MSbar_alpha_mu02,alpha_pars(1,:),MSbarmu02,minmass2)
               call MSbar_as( minmass2,asminmass2)
               alpha_th_sx(1)= MSbar_alpha_step(alphamin,alpha_pars(1,:),asminmass2,minmass2,threshold_posi_sx(1))
               alpha_th_dx=alpha_th_sx/(1d0+coeff*alpha_th_sx(1)/6d0/pi)               
            else
               mu02interval=2
               alpha_th_dx(1)= MSbar_alpha_back(MSbar_alpha_mu02,alpha_pars(2,:),MSbarmu02           ,threshold_posi_dx(1))
               alpha_th_sx=alpha_th_dx/(1d0-coeff*alpha_th_dx(1)/6d0/pi)
               alphamin=MSbar_alpha_back(alpha_th_sx(1),alpha_pars(1,:),threshold_posi_sx(1),minmass2)
            endif
         elseif(decouplflag.eq.1) then
            nintervals=2!1
            nth=nintervals-1
            threshold_posi_sx(1)=mt2-tinygap
            threshold_posi_dx(1)=mt2+tinygap


            if(MSbarmu02.le.threshold_posi_sx(1)) then ! evolve from sx to dx
               mu02interval=1
               alphamin=MSbar_alpha_back(MSbar_alpha_mu02,alpha_pars(1,:),MSbarmu02,minmass2)
               call MSbar_as( minmass2,asminmass2)
               alpha_th_sx(1)= MSbar_alpha_step(alphamin,alpha_pars(1,:),asminmass2,minmass2,threshold_posi_sx(1))
c     which scale to use in as or a for the matching (sx/dx) is irrelevant: a(mt>) -a(mt<)=O(a^2)
c     as(mt>) -as(mt<)=O(as^3) and these orders are beyond accuracy
               call MSbar_as(   threshold_posi_dx(2),as) ! DX FOR TUNED COMPARISON
               alpha_th_dx(1)= jump_a_top_fwd(coeff,match0,match1,match2,as,alpha_th_sx(1))
               
            else
               mu02interval=2

               alpha_th_dx(1)= MSbar_alpha_back(MSbar_alpha_mu02,alpha_pars(2,:),MSbarmu02           ,threshold_posi_dx(1))
c     which scale to use in as or a for the matching (sx/dx) is irrelevant: a(mt>) -a(mt<)=O(a^2)
c     as(mt>) -as(mt<)=O(as^3) and these orders are beyond accuracy
               call MSbar_as(   threshold_posi_dx(1),as) ! DX FOR TUNED COMPARISON
               alpha_th_sx(1)= jump_a_top_bck(coeff,match0,match1,match2,as,alpha_th_dx(1))

               alphamin=MSbar_alpha_back(alpha_th_sx(1),alpha_pars(1,:),threshold_posi_sx(1),minmass2)
            endif
         elseif(decouplflag.eq.0) then
            nintervals=1
            nth=nintervals-1
            mu02interval=1
            alphamin=MSbar_alpha_back(MSbar_alpha_mu02,alpha_pars(1,:),MSbarmu02,minmass2)
c     in this case, no thresholds
         endif


c     just a protection: avoid that the initial condition is degenerate with a threshold
         
         if(thresholdcorrs) then
            do i1=1,nth
               if(MSbarmu02.gt.(threshold_posi_sx(i1)-local_eps).and.
     +            MSbarmu02.lt.(threshold_posi_dx(i1)+local_eps)) then
                  write(*,*)"please, do not use an initial scale"
                  write(*,*)"degenerate with threshold positions"
                  stop
               endif
            enddo
         endif

         
      endif

      
c     check if the scale is at some 'known' point ! note that eps=1/2 gap, so the identification should be ok
      if(abs(scale2fin-MSbarmu02).lt.local_eps) then
         alphafin=MSbar_alpha_mu02
         return
      endif

      if(abs(scale2fin-minmass2).lt.local_eps) then
         alphafin=alphamin
         return
      endif
      
      do i1=1,nth
         if(abs(scale2fin-threshold_posi_sx(i1)).lt.local_eps) then
            alphafin=alpha_th_sx(i1)
            return
         endif
         if(abs(scale2fin-threshold_posi_dx(i1)).lt.local_eps) then
            alphafin=alpha_th_dx(i1)
            return
         endif
      enddo

c     if not already known, compute it starting from the nearest known
c     find scale position
c     IF there is a GAP between SX and DX: consider carefully the case mu in GAP: TBA
      muf2interval=1
      do i1=nth,1,-1
         if(scale2fin.gt.threshold_posi_dx(i1) ) then
            muf2interval=i1+1
            goto 110
         endif
      enddo
 110  continue


!     evolve from the nearest (from the left) threshold (or from minmass2)
      if(muf2interval.eq.1) then
         call MSbar_as( minmass2,asmu02)
         alphafin= MSbar_alpha_step(alphamin,
     +        alpha_pars(muf2interval,:),asmu02,
     +        minmass2,scale2fin)
      else
         call MSbar_as(  threshold_posi_dx(muf2interval-1),asmu02)
         alphafin= MSbar_alpha_step(alpha_th_dx(muf2interval-1),
     +        alpha_pars(muf2interval,:),asmu02,
     +        threshold_posi_dx(muf2interval-1),scale2fin)

      endif
      
      end      
c     pars=lam(1..4),nnqq
      subroutine MSbar_sw2_step(mu02,mu2,pars,sw2in,sw2out)
      implicit none
      include 'pwhg_math.h'
      real*8 mu02,mu2,pars(5),sw2in,sw2out
      real*8 ain,aout,asin,asout,sigin,sigout,l,la
      real*8 z3
      parameter(z3=1.2020569031595942853997382d0)
      
      call V2_MSbar_alpha(mu02,ain )
      call V2_MSbar_alpha(mu2, aout)
      asin  =0d0
      asout =0d0
      sigin =0d0
      sigout=0d0
      if(pars(3).gt.0d0) then   ! lam3>0 only when including HO
         call MSbar_as(mu02,asin )
         call MSbar_as(mu2 ,asout)
         sigin =(asin /pi)**2*(5d0/36d0)*(11d0-24d0*z3)/(33d0-2d0*pars(5))
         sigout=(asout/pi)**2*(5d0/36d0)*(11d0-24d0*z3)/(33d0-2d0*pars(5))
      endif
      l=log(mu2/mu02)
      la=log(aout/ain)
      sw2out=aout/ain*sw2in+pars(1)*(1d0-aout/ain)
     +     +(aout/pi)*( pars(2)*l/3d0
     +                  +3d0*pars(3)*la/4d0
     +                  +pars(4)*(sigin-sigout) )
      end
cccccccccccccccccccccccccccccccccccc


** Subroutine for the calculation of the running of sw2
*
*     Equation written as Eqs. 435-437 of arXiv:1912.06823
*     -mu2 d/dmu2 deltasw2(mu2) = cw sw/MZ2 (SigmaAZT(MZ2)+SigmaAZT(0))_UV
*      which, for s0 and s1 > mt2 becomes
*     -mu2 d/dmu2 deltasw2(mu2) = alpha(mu2)/4/pi * (11/3 sw2(mu2)+19/6)
*     top quark and W boson decoupling are implemented by subtracting
*     the corresponding contributions
      subroutine V2_MSbar_sin2W(scale2fin,sw2fin)
      implicit none
      include 'MSbar.h'
      include 'pwhg_em.h'
      include 'pwhg_math.h'
      include 'PhysPars.h'
      include 'pwhg_physpar.h'
      real*8 scale2fin,sw2fin ! in,in,in,OUT
      integer ini
      data ini/0/
      save ini

      real*8 local_eps
      parameter(local_eps=0.5d-8)
      
      integer mu02interval      ! 1=sx,2=center,3=dx (
      save mu02interval

      real*8 tinygap
      save tinygap

      integer i1,muf2interval
      
      integer nintervals,nth
      real*8 threshold_posi_sx(2),threshold_posi_dx(2),sw2_mw_mt,sw2_mt_mw,sw2_th_sx(3),sw2_th_dx(3)
      save nintervals,nth,threshold_posi_sx,threshold_posi_dx,sw2_mt_mw,sw2_th_sx,sw2_th_dx


      real*8 coeff,xx
      save coeff,xx

      real*8 pars(5),ap,am,topjump
      
      if(ini.eq.0) then

         ini=1

         call compute_lambdas
         
         tinygap=0d0
         coeff=0d0
         xx= 3d0/8d0! qu*tu/2/qu**2
         if(thresholdcorrs) then
            tinygap=1d-8       ! educated guess   
            coeff=1d0
         endif

c     initialize thresholds and related intervals
         if(decouplflag.eq.3) then
            nintervals=3
            nth=nintervals-1
            threshold_posi_sx(1)=mw2_threshold_sw2-tinygap
            threshold_posi_sx(2)=mt2            -tinygap
            threshold_posi_dx(1)=mw2_threshold_sw2+tinygap
            threshold_posi_dx(2)=mt2            +tinygap

            
            
c     compute value at threshold (sx and dx might differ because of threshold corrs)
            if(MSbarmu02.le.threshold_posi_sx(1)) then
               mu02interval=1
               pars=(/lam1(1),lam2(1),lam3(1),lam4(1),nqsigma(1)/)
               call MSbar_sw2_step(MSbarmu02           ,threshold_posi_sx(1),pars,MSbar_sw2_mu02,sw2_th_sx(1))
               sw2_th_dx(1)=(1d0-coeff)*sw2_th_sx(1)+coeff*(1d0-alpha_th_dx(1)*(1d0-sw2_th_sx(1))/alpha_th_sx(1))
               pars=(/lam1(2),lam2(2),lam3(2),lam4(2),nqsigma(2)/)
               call MSbar_sw2_step(threshold_posi_dx(1),threshold_posi_sx(2),pars,sw2_th_dx(1)  ,sw2_th_sx(2))
               topjump=0d0
               if(.not.excludeHOrun) then
                  call V2_MSbar_alpha(threshold_posi_sx(2),am )
                  call V2_MSbar_alpha(threshold_posi_dx(2),ap )
                  topjump=coeff*((ap/am-1d0)*sw2_th_sx(2)+xx*(1d0-ap/am))
               endif
               sw2_th_dx(2)=sw2_th_sx(2)+topjump
            elseif( MSbarmu02.gt.threshold_posi_dx(1).and.
     +              MSbarmu02.le.threshold_posi_sx(2)) then
               mu02interval=2
               pars=(/lam1(2),lam2(2),lam3(2),lam4(2),nqsigma(2)/)
               call MSbar_sw2_step(MSbarmu02           ,threshold_posi_dx(1),pars,MSbar_sw2_mu02,sw2_th_dx(1))
               sw2_th_sx(1)=(1d0-coeff)*sw2_th_dx(1)+coeff*(1d0-alpha_th_sx(1)*(1d0-sw2_th_dx(1))/alpha_th_dx(1))
               call MSbar_sw2_step(MSbarmu02           ,threshold_posi_sx(2),pars,MSbar_sw2_mu02,sw2_th_sx(2))
               topjump=0d0
               if(.not.excludeHOrun) then
                  call V2_MSbar_alpha(threshold_posi_sx(2),am )
                  call V2_MSbar_alpha(threshold_posi_dx(2),ap )
                  topjump=coeff*((ap/am-1d0)*sw2_th_sx(2)+xx*(1d0-ap/am))
               endif
               sw2_th_dx(2)=sw2_th_sx(2)+topjump
            elseif(MSbarmu02.gt.threshold_posi_dx(2)) then
               mu02interval=3
               pars=(/lam1(3),lam2(3),lam3(3),lam4(3),nqsigma(3)/)
               call MSbar_sw2_step(MSbarmu02           ,threshold_posi_dx(2),pars,MSbar_sw2_mu02,sw2_th_dx(2))
               topjump=0d0
               if(.not.excludeHOrun) then
                  call V2_MSbar_alpha(threshold_posi_sx(2),am )
                  call V2_MSbar_alpha(threshold_posi_dx(2),ap )
                  topjump=coeff*((am/ap-1d0)*sw2_th_dx(2)+xx*(1d0-am/ap))
               endif
               sw2_th_sx(2)=sw2_th_dx(2)+topjump
               
               pars=(/lam1(2),lam2(2),lam3(2),lam4(2),nqsigma(2)/)
               call MSbar_sw2_step(threshold_posi_sx(2),threshold_posi_dx(1),pars,sw2_th_sx(2)  ,sw2_th_dx(1))
               sw2_th_sx(1)=(1d0-coeff)*sw2_th_dx(1)+coeff*(1d0-alpha_th_sx(1)*(1d0-sw2_th_dx(1))/alpha_th_dx(1))
            endif
         elseif(decouplflag.eq.2) then
            nintervals=2
            nth=nintervals-1
            threshold_posi_sx(1)=mw2_threshold_sw2-tinygap
            threshold_posi_dx(1)=mw2_threshold_sw2+tinygap
            
            if(MSbarmu02.le.threshold_posi_sx(1)) then
               mu02interval=1
               pars=(/lam1(1),lam2(1),lam3(1),lam4(1),nqsigma(1)/)
               call MSbar_sw2_step(MSbarmu02           ,threshold_posi_sx(1),pars,MSbar_sw2_mu02,sw2_th_sx(1))
               sw2_th_dx=(1d0-coeff)*sw2_th_sx(1)+coeff*(1d0-alpha_th_dx(1)*(1d0-sw2_th_sx(1))/alpha_th_sx(1))
            else
               mu02interval=2
               pars=(/lam1(2),lam2(2),lam3(2),lam4(2),nqsigma(2)/)
               call MSbar_sw2_step(MSbarmu02           ,threshold_posi_dx(1),pars,MSbar_sw2_mu02,sw2_th_dx(1))
               sw2_th_sx=(1d0-coeff)*sw2_th_dx(1)+coeff*(1d0-alpha_th_sx(1)*(1d0-sw2_th_dx(1))/alpha_th_dx(1))
            endif
         elseif(decouplflag.eq.1) then
            nintervals=2!1
            nth=nintervals-1
            threshold_posi_sx(1)=mt2-tinygap
            threshold_posi_dx(1)=mt2+tinygap

            if(MSbarmu02.le.threshold_posi_sx(1)) then
               mu02interval=1
               pars=(/lam1(1),lam2(1),lam3(1),lam4(1),nqsigma(1)/)
               call MSbar_sw2_step(MSbarmu02           ,threshold_posi_sx(1),pars,MSbar_sw2_mu02,sw2_th_sx(1))
               topjump=0d0
               if(.not.excludeHOrun) then
                  call V2_MSbar_alpha(threshold_posi_sx(1),am )
                  call V2_MSbar_alpha(threshold_posi_dx(1),ap )
                  topjump=coeff*((ap/am-1d0)*sw2_th_sx(1)+xx*(1d0-ap/am))
               endif
               sw2_th_dx(1)=sw2_th_sx(1)+topjump
               
            else
               mu02interval=2
               pars=(/lam1(2),lam2(2),lam3(2),lam4(2),nqsigma(2)/)
               call MSbar_sw2_step(MSbarmu02           ,threshold_posi_dx(1),pars,MSbar_sw2_mu02,sw2_th_dx(1))
               topjump=0d0
               if(.not.excludeHOrun) then
                  call V2_MSbar_alpha(threshold_posi_sx(1),am )
                  call V2_MSbar_alpha(threshold_posi_dx(1),ap )
                  topjump=coeff*((am/ap-1d0)*sw2_th_dx(1)+xx*(1d0-am/ap))
               endif
               sw2_th_sx(1)=sw2_th_dx(1)+topjump
            endif
         elseif(decouplflag.eq.0) then
            nintervals=1
            nth=nintervals-1
            mu02interval=1

c     in this case, no thresholds
         endif

         if(thresholdcorrs) then
            do i1=1,nth
               if(MSbarmu02.gt.(threshold_posi_sx(i1)-local_eps).and.
     +            MSbarmu02.lt.(threshold_posi_dx(i1)+local_eps)) then
                  write(*,*)"please, do not use an initial scale"
                  write(*,*)"degenerate with threshold positions"
                  stop
               endif
            enddo
         endif

         
      endif

c     check if the scale is at some 'known' point
      if(abs(scale2fin-MSbarmu02).lt.local_eps) then
         sw2fin=MSbar_sw2_mu02
         return
      endif
      do i1=1,nth
         if(abs(scale2fin-threshold_posi_sx(i1)).lt.local_eps) then
            sw2fin=sw2_th_sx(i1)
            return
         endif
         if(abs(scale2fin-threshold_posi_dx(i1)).lt.local_eps) then
            sw2fin=sw2_th_dx(i1)
            return
         endif
      enddo

c     if not already known, compute it starting from the nearest known
c     find scale position
c     IF there is a GAP between SX and DX: consider carefully the case mu in GAP: TBA
      muf2interval=1
      do i1=nth,1,-1
         if(scale2fin.gt.threshold_posi_dx(i1) ) then
            muf2interval=i1+1
            goto 110
         endif
      enddo
 110  continue
c     if mu2in and mu2fin in the same interval, no threshold crossing: easy
      if(mu02interval.eq.muf2interval) then
         pars=(/lam1(mu02interval),lam2(mu02interval),lam3(mu02interval),lam4(mu02interval),nqsigma(mu02interval)/)
         call MSbar_sw2_step(MSbarmu02,scale2fin,pars,MSbar_sw2_mu02,sw2fin)
         return
      endif

      if(muf2interval.gt.mu02interval) then ! evolve from the nearest (from the left) threshold
         pars=(/lam1(muf2interval),lam2(muf2interval),lam3(muf2interval),lam4(muf2interval),nqsigma(muf2interval)/)
         call MSbar_sw2_step(threshold_posi_dx(muf2interval-1),scale2fin,
     +        pars,sw2_th_dx(muf2interval-1),sw2fin)
         return
      else                      ! evolve from the nearest (from the left) threshold
         pars=(/lam1(muf2interval),lam2(muf2interval),lam3(muf2interval),lam4(muf2interval),nqsigma(muf2interval)/)
         call MSbar_sw2_step(threshold_posi_sx(muf2interval),scale2fin,
     +        pars,sw2_th_sx(muf2interval),sw2fin)
         return
      endif
      
      end
      
cccccccccccccccccccccccccccccccccccccccccccccccccccccc    
      subroutine backwardevolveas(mu2min,asmu2min,mu2max,asmu2max,nq)
      implicit none             ! out=asmu2min
      include 'MSbar.h'
      real*8 mu2min,asmu2min,mu2max,asmu2max
      integer nq
      real*8 a1,a2,am,fm,f1,f2
      real*8   MSbar_as_step
      external MSbar_as_step
      integer i1

      if(mu2min.eq.mu2max) then
         asmu2min=asmu2max
         return
      endif
      
c     as decreases and is in the smooth regiom
      a1=1d0
      a2=asmu2max
      f1=asmu2max-MSbar_as_step(nq,mu2min,mu2max,a1)
      f2=asmu2max-MSbar_as_step(nq,mu2min,mu2max,a2)
      if(f1*f2.gt.0d0) then
         write(*,*)'something bad happened in backwardevolveas'
         write(*,*) sqrt(mu2min),sqrt(mu2max)
         write(*,*) a1,f1
         write(*,*) a2,f2
         stop
      endif
      do i1=1,maxitermin
         am=(a1+a2)/2d0
         if(abs(am/a1-1d0).lt.tolerance) then
            asmu2min=am
            return
         endif
         if(abs(am/a2-1d0).lt.tolerance) then
            asmu2min=am
            return
         endif
         fm=asmu2max-MSbar_as_step(nq,mu2min,mu2max,am)
         if(abs(fm).lt.tolerance) then
            asmu2min=am
            return
         endif
         if(fm*f1.lt.0d0) then
            a1=a1
            a2=am
            f2=asmu2max-MSbar_as_step(nq,mu2min,mu2max,a2)
         elseif(fm*f2.lt.0d0) then
            a1=am
            a2=a2
            f1=asmu2max-MSbar_as_step(nq,mu2min,mu2max,a1)
         else
            write(*,*)'something bad in backwardevolveas'
            stop
         endif
      enddo

      write(*,*)'something bad in backwardevolveas 2'
      stop
      
      end

      function jump_a_top_fwd(coeff,match0,match1,match2,as,asx)
      implicit none
      include 'pwhg_math.h'
      real*8 coeff,match0,match1,match2,as,asx,jump_a_top_fwd
      integer ini
      data ini/0/
      save ini
      real*8   powheginput
      external powheginput

      real*8 cas,cas2
      save   cas,cas2
      
      if(ini.eq.0) then
         ini=1
         cas =1d0/pi
         cas2=1d0/pi**2
         if(powheginput("#OFFas_aMS").gt.0d0) then
            cas=0d0
            cas2=0d0
         endif
         if(powheginput("#OFFas2_aMS").gt.0d0) then
            cas2=0d0
         endif
      endif
      
      jump_a_top_fwd=asx/
     1              (1d0-coeff*4*asx/9/pi
     .             *     (as*(cas*match1+cas2*as*match2)
     2     +asx/pi*match0/3))


      
      end


      function jump_a_top_bck(coeff,match0,match1,match2,as,adx)
      implicit none
      include 'pwhg_math.h'
      include 'MSbar.h'
      real*8 coeff,match0,match1,match2,as,adx,jump_a_top_bck
      real*8 a1,a2,am,fm,f1,f2
      real*8 jump_a_top_fwd
      external jump_a_top_fwd
      integer i1

      if(coeff.eq.0d0) then
         jump_a_top_bck=adx ! no discontinuity!
         return
      endif

      if((match0+match1+match2).eq.0d0) then
         jump_a_top_bck= adx! no discontinuity!
         return
      endif
         
      a1=adx-0.1d0*adx
      a2=adx
      f1=adx-jump_a_top_fwd(coeff,match0,match1,match2,as,a1)
      f2=adx-jump_a_top_fwd(coeff,match0,match1,match2,as,a2)
      if(f1*f2.gt.0d0) then
         write(*,*)'something bad happened in jump_a_top_bck'
         write(*,*) a1,f1
         write(*,*) a2,f2
         stop
      endif
      do i1=1,maxitermin
         am=(a1+a2)/2d0
         if(abs(am/a1-1d0).lt.tolerance) then
            jump_a_top_bck=am
            return
         endif
         if(abs(am/a2-1d0).lt.tolerance) then
            jump_a_top_bck=am
            return
         endif
         fm=adx-jump_a_top_fwd(coeff,match0,match1,match2,as,am)
         if(abs(fm).lt.tolerance) then
            jump_a_top_bck=am
            return
         endif
         if(fm*f1.lt.0d0) then
            a1=a1
            a2=am
            f2=adx-jump_a_top_fwd(coeff,match0,match1,match2,as,a2)
         elseif(fm*f2.lt.0d0) then
            a1=am
            a2=a2
            f1=adx-jump_a_top_fwd(coeff,match0,match1,match2,as,a1)
         else
            write(*,*)'something bad in jump_a_top_bck'
            stop
         endif
      enddo

      write(*,*)'something bad in backwardevolveas 2'
      stop
      
      end
      
