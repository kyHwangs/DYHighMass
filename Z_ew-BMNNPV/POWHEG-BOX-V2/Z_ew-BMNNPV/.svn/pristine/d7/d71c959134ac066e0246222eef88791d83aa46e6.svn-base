      subroutine init_couplings
      implicit none
      include 'PhysPars.h'
      include 'pwhg_st.h'
      include 'mathx.h'
      include 'pwhg_math.h'
      include 'nlegborn.h'
      include 'pwhg_kn.h'
      include 'pwhg_physpar.h'
      include 'LesHouches.h'
      include 'pwhg_em.h'
      include 'pwhg_flg.h'
      include 'MSbar.h'

       
c.....mauro-pair b
      real*8 saveaem0
      common/csaveaem0/saveaem0
      save  /csaveaem0/
c.....mauro-pair e      

c.....mauro-had-b
      integer da_had_from_fit,fit
      common/cda_had/da_had_from_fit,fit
      save /cda_had/
c.....mauro-had-e      
      real * 8 powheginput
      external powheginput
      real *8 decmass
      common/clepmass/decmass
      real*8 mlep2,resc_em_alpha
      common/leptmass/mlep2
c     renormalization scheme
c     0 -> alpha(0)
c     1 -> alpha(mz)
c     2 -> gmu
c.....added for scheme 3 b
c     3 -> alpha(partonic_s)=alpha(0)/(1-delta alpha (partonic_s))
c     4 -> alpha(0) Gfermi MZ
c.....added for scheme 3 e      
      integer cmpmass
      integer iftoptmp
      real * 8 cmass, bmass
      integer j
      real*8 s2effin,mwout,tmp
      real*8 osWmass,osWwidth,osZmass,osZwidth
c.....mauro agfmz b
      complex*16 xx
c.....mauro agfmz e
      logical noh
      common/cnoh/noh
c.....mauro-b/f-b
      logical dyqedonly,dyweakonly
      common/split_ew/dyqedonly,dyweakonly ! only for the if statement
      logical bosonly,fermonly
      real*8 boscoeff,fermcoeff
      common/cbosonlyfermonly/boscoeff,fermcoeff
c.....mauro-b/f-e
c.....mauro-propz-schemes-b      
      logical cla,fs_scheme,ps_scheme
      common/zpropschemes/cla,fs_scheme,ps_scheme
c.....mauro-propz-schemes-e
      real*8 daMS
      complex*16 da1,da2

      logical sc4az
      common/flagsc4/sc4az

      integer flagqed
      common/cflagqed/flagqed
      
      save

      qu =  2d0/3d0
      qd = -1d0/3d0
      ql = -1d0
      
c.....mauro-propz-schemes-b      
      cla=.true.
      fs_scheme=.false.
      ps_scheme=.false.
      fs_scheme=powheginput("#FS_scheme").gt.0
      ps_scheme=powheginput("#PS_scheme").gt.0
      if(fs_scheme.and.ps_scheme) then
         write(*,*)'FS_scheme and PS_scheme not compatible'
         stop
      endif
      if(fs_scheme.or.ps_scheme) then
         cla=.false.
         if(powheginput("#complexmasses").gt.0) then
            write(*,*)'FS_scheme and PS_scheme not compatible with CMS'
            stop
         endif
      endif 
c.....mauro-propz-schemes-e

      scheme = powheginput("#scheme")
      if (scheme.lt.0d0) scheme = 0
      
c.....mauro-b/f-b
      boscoeff =1d0
      fermcoeff=1d0
      bosonly =powheginput("#only_bos_corr") .gt.0d0
      fermonly=powheginput("#only_ferm_corr").gt.0d0
      if(bosonly.and.fermonly)then
         write(*,*)' only_bos_corr and only_ferm_corr cannot be'//
     +        ' true at the same time, stop'
         stop
      endif
      if( bosonly) fermcoeff=0d0
      if(fermonly) boscoeff =0d0
c dyweakonly set in init_processes befor calling init_couplings      
      if((fermcoeff*boscoeff).eq.0d0.and..not.dyweakonly) then
         write(*,*)'the splitting of fermionic and bosonic corrs '
     +        //' should be used only for the weak-only option, stop'
         stop
      endif
      if(bosonly.and.powheginput("#ew_ho").gt.0d0) then
         write(*,*)'the h.o. corrections are only fermionic, stop'
         stop
      endif
      if(bosonly.and.powheginput("#ew_ho_only").gt.0d0) then
         write(*,*)'the h.o. corrections are only fermionic, stop'
         stop
      endif
c.....mauro-b/f-e      
      
      noh=.not.(powheginput("#Hinlept2point").gt.0d0) ! only for cross-chek: DO NOT USE! NEVER!
      
c.....mauro-had-b
      da_had_from_fit=nint(powheginput("#da_had_from_fit"))
      if(da_had_from_fit.gt.0) then
c     fit=0 only for debug, the 'perturbative' running is still used
c     fit=1 fit by jegerlehner
c     fit=2 fit by teubner
         fit=nint(powheginput("#fit"))

         if(fit.le.0) then
            write(*,*)'**** WARNING ***'
            write(*,*)' fit<=0 means that no fit is used for alpha'
            write(*,*)' this is the same as using '
            write(*,*)' da_had_from_fit.le.0      '
         endif
      endif
c.....mauro-had-e      
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccc   INDEPENDENT QUANTITIES       
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      ph_alphaem = powheginput("#alphaem")
      if (ph_alphaem.le.0d0) ph_alphaem = 1d0/137.0359909956391d0
c                                              137.0359909956391
      em_alpha = ph_alphaem      
      if(.not.flg_with_em) then
         em_alpha = 0
      endif
c.....mauro-pair b
      saveaem0=em_alpha
c.....mauro-pair e                  
      physpar_aem = ph_alphaem


c     mauro separazione ir-uv
      mudim2 = powheginput("#ewscale") ! UV 
      if(mudim2.lt.0d0) mudim2=1d0
c      write(*,*)'it was',em_muren2
c      stop
      em_muren2= powheginput("#ewIRscale") ! UV
      if(em_muren2.lt.0d0) em_muren2=1d0

      if(em_muren2.ne.1d0) then
         write(*,*)'please note that the qed ir scale is NEVER running'
      endif

! (perturbative running of alpha) overwritten when computing matels (setstrongcpupling)
c Boson masses and witdhs
      ph_Zmass = powheginput("#Zmass")
      if (ph_Zmass.le.0d0) ph_Zmass  = 91.1876d0     
      ph_Zwidth = powheginput("#Zwidth")
      if (ph_Zwidth.le.0d0) ph_Zwidth =  2.4952d0

      ph_Wmass = powheginput("#Wmass")
      if (ph_Wmass.le.0d0) ph_Wmass  = 80.385d0     
      ph_Wwidth = powheginput("#Wwidth")
      if (ph_Wwidth.le.0d0) ph_Wwidth =  2.085d0
      ph_Hmass = powheginput("#Hmass")

      if (ph_Hmass.le.0d0) ph_Hmass  = 125.d0
      ph_Hwidth = powheginput("#Hwidth")
      if (ph_Hwidth.le.0d0) ph_Hwidth =  0.01d0

c Quark masses
      ph_mTop = powheginput("#Tmass")
      if (ph_mTop.le.0d0) ph_mTop = 173d0

      ph_mBot = powheginput("#Bmass")
      if (ph_mBot.le.0d0) ph_mBot = 4.7d0

      ph_mCha = powheginput("#Cmass")
      if (ph_mCha.le.0d0) ph_mCha = 1.2d0

      ph_mStr = powheginput("#Smass")
      if (ph_mStr.le.0d0) ph_mStr = 0.15d0

      ph_mUp = powheginput("#Umass")
      if (ph_mUp.le.0d0) ph_mUp = 6.9165474707499480d-002 !0.06983d0

      ph_mDown = powheginput("#Dmass")
      if (ph_mDown.le.0d0) ph_mDown = 0.06984d0


c Lepton masses
      ph_mEl = powheginput("#Elmass")
      if (ph_mEl.le.0d0) ph_mEl = 0.51099907d-3

      ph_mMuon = powheginput("#Mumass")
      if (ph_mMuon.le.0d0) ph_mMuon = 0.1056583d0

      ph_mTau = powheginput("#Taumass")
      if (ph_mTau.le.0d0) ph_mTau = 1.7770500d0


      physpar_ml(1)=ph_mEl
      physpar_ml(2)=ph_mMuon
      physpar_ml(3)=ph_mTau
c

c     number of light flavors
      st_nlight = 5
      
c      
      s2effin = powheginput("#s2eff")
      if (s2effin.gt.0d0) then
         call s2thetaeff_l(ph_Hmass,ph_mTop,ph_Zmass,s2effin,mwout)
         ph_Wmass= mwout
c.....mauro-dswren-b
         if(powheginput("#use-s2effin").gt.0d0) then
            write(*,*)'this two options cannot be true at the same time'
            stop
         endif
c.....mauro-dswren-e         
      endif
c     ph_Wmass and pw_Z mass are intended to be on-shell masses (LEP style).
c     they need to be converted to complex pole positions
c

c.....mauro-dswren-b      
      if(powheginput("#use-s2effin").le.0d0.and.scheme.ne.5) then
c.....mauro-dswren-e         
         osWmass= ph_Wmass
         osWwidth= ph_Wwidth
         ph_Wmass= ph_Wmass/sqrt(1.d0+(ph_Wwidth/ph_Wmass)**2)
         ph_Wwidth= ph_Wwidth/sqrt(1.d0+(ph_Wwidth/osWmass)**2)
c.....mauro-dswren-b         
      else
         write(*,*)'we are not converting GammaW in the sw scheme'
      endif
c.....mauro-dswren-e
      if(powheginput("#testtuning").gt.0d0) then ! take mw as pole value, do not convert
         if(.not.ps_scheme) then
            write(*,*)'wrong settings for test'
            stop
         endif
         if(scheme.ne.2) then
            write(*,*)'wrong settings for test'
            stop
         endif
         ph_Wmass = powheginput("#Wmass")
      endif
         
         
      osZmass= ph_Zmass
      osZwidth= ph_Zwidth
      ph_Zmass= ph_Zmass/sqrt(1.d0+(ph_Zwidth/ph_Zmass)**2)
      ph_Zwidth= ph_Zwidth/sqrt(1.d0+(ph_Zwidth/osZmass)**2)

c.....mauro-dswren-b
c     cw is mw(pole)/mz(pole), so for this scheme the conversion is different:
c     at this stage ph_zmass is already the pole z mass, the resulting W mass
c     should not be converted
      if(powheginput("#use-s2effin").gt.0d0) then
         ph_wmass=sqrt(
     +        ph_zmass**2*(1d0-powheginput("#use-s2effin")))

         ph_wwidth=sqrt(
     +        ph_zwidth**2*(1d0-powheginput("#use-s2effin"))) ! should be irrelevant anyhow

         write(*,*)'using  renormalization  scheme with dsw fixed form'
         write(*,*)'gamma(Z->e+e-). The all-order s2eff set to:',
     +        powheginput("#use-s2effin")
         write(*,*)'(pole value          ) mz=',ph_zmass
         write(*,*)'(derived -pole- value) mw=',ph_wmass
         write(*,*)'(pole value          ) wz=',ph_zwidth
         write(*,*)'(derived -pole- value) ww=',ph_wwidth
      endif

      if(scheme.eq.5) then
         MSbarmu02=powheginput("#MSbarmu02")
         if(MSbarmu02.lt.0d0) MSbarmu02=ph_Zmass**2
         thresholdcorrs=powheginput("#OFFthreshcorrs").le.0d0
         if(MSbarmu02.lt.400d0) then ! 20 GeV**2
            write(*,*)'please choose MSbarmu02 in the '
            write(*,*)'perturbative regime for QCD '
            stop
         endif
         MSbar_alpha_mu02=powheginput("#MSbar_alpha_mu02")
         MSbar_sw2_mu02  =powheginput("#MSbar_sw2_mu02")
         if(MSbar_sw2_mu02.le.0d0) MSbar_sw2_mu02=0.23122d0

         ph_wmass=sqrt(ph_zmass**2*(1d0-MSbar_sw2_mu02))   ! dummies, redefined point by point
         ph_wwidth=sqrt(ph_zwidth**2*(1d0-MSbar_sw2_mu02)) ! should be irrelevant anyhow
c     used to decide decoupling strategies

         decouplflag=0
         decouplemt=.not.(powheginput("#decouplemtOFF").gt.0d0)
         decouplemw=.not.(powheginput("#decouplemwOFF").gt.0d0)
         if(decouplemt) decouplflag=1
         if(decouplemw) decouplflag=2
         if(decouplemw.and.decouplemt) decouplflag=3

         if(decouplflag.lt.0.or.decouplflag.gt.3) then
            write(*,*)'decouplflag',decouplflag,'not forseen: stop'
            stop
         endif

         if(thresholdcorrs) then
            write(*,*)"==============================="
            write(*,*)"using threshold corrections"
            write(*,*)"==============================="
         endif


         excludeHOrun=powheginput("#excludeHOrun").gt.0d0
         if(excludeHOrun) then
            write(*,*)"sw2 and alpha running at NLO"
         else
            write(*,*)"sw2 and alpha running at NLO+HO"
         endif

         minmass2=(2d0*ph_mbot+20d0)**2 ! scales below this are not considered (stop in phase space)
         
         write(*,*)'techinical reference scale for running',minmass2
         write(*,*)'due to an expansion in the expression of 9803453'
         write(*,*)' there is a residual dependence coming from '
         write(*,*)'strong corrs, but beyond the declared accuracy'
         write(*,*)'If nodecoupling is used and extremely wide '
         write(*,*)'mass windows (many tens of TeV) are considered,'
         write(*,*)'this might be an issue'
         
      endif
      
c.....mauro-dswren-e

      
c     Set here lepton and quark masses for momentum reshuffle in the LHE event file
      do j=1,st_nlight         
         physpar_mq(j)=0d0
      enddo
c     read eventual c and b masses from the input file
      cmass=powheginput("#cmass_lhe")
      if (cmass.gt.0d0) physpar_mq(4)=cmass
      bmass=powheginput("#bmass_lhe")
      if (bmass.gt.0d0) physpar_mq(5)=bmass




      iftoptmp = powheginput("#iftopinloop")
c     default changed: unless explicitely 0, set to true!
      if (iftoptmp.ne.0d0) iftoptmp = 1
      
      if (iftoptmp.eq.0) then
          iftopinloop = .false.
      else
          iftopinloop = .true.
      endif

      write(*,*)'????????????????????????????'
      write(*,*)'iftopinloop',iftopinloop
      
      ph_gmu = powheginput("#gmu")
      if (ph_gmu.le.0) ph_gmu = 1.1663787d-5

      ph_alpha_mz = powheginput("#alphaem_z")
      if (ph_alpha_mz.le.0d0) ph_alpha_mz = 1d0/128.95072067974729d0 ! as actually computed


      
c     number of light flavors
      st_nlight = 5

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccc   DEPENDENT QUANTITIES       
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


*
      epsilon = 1d-40

*
** fermion masses
*
      me  = ph_mEl
      mm  = ph_mMuon
      mtl = ph_mTau
      me2 = me*me
      mm2 = mm*mm
      mtl2= mtl*mtl

      mu= ph_mUp
      md= ph_mDown
      mu2= mu*mu
      md2= md*md

      mc= ph_mCha
      ms= ph_mStr
      mc2= mc*mc
      ms2= ms*ms

      mt= ph_mTop
      mb= ph_mBot
      mt2= mt*mt
      mb2= mb*mb

*  mass of final state lepton
      if(lprup(1).eq.10011) then
         decmass=ph_mEl
      elseif(lprup(1).eq.10013) then
         decmass=ph_mMuon
      elseif(lprup(1).eq.10015) then
         decmass=ph_mTau
      endif   

      mlep2=decmass*decmass

*
** couplings / boson masses (cw = mw/mz)
*
c     changed default: if NOT explicitly 0, use complexmasses (unless PS or FS already selected)
      
      if(fs_scheme.or.ps_scheme) then
         cmpmass = powheginput("#complexmasses")
         if(cmpmass.gt.0d0) then
            write(*,*)'already using PS or FS scheme, CMS not allowed'
            stop
         else
            cmpmass=0d0
         endif
      else
         cmpmass = powheginput("#complexmasses")
         if (cmpmass.ne.0) then
            cmpmass  = 1d0
            cla      =.false.   ! to avoid flag mistakes  
            fs_scheme=.false.
            ps_scheme=.false.
         endif
      endif


      if(cmpmass.eq.0.and..not.fs_scheme.and..not.ps_scheme) then
         write(*,*)'inconsistent options for Z resonance'
         stop
      endif

      flagqed=nint(powheginput("#flagqed"))
      if(flagqed.lt.0) flagqed=0 ! 1-cms-like 2 cla-like
      if(cmpmass.eq.1) flagqed=0
c     tentativo
      if(fs_scheme.or.ps_scheme) flagqed=1

      
      if(cla) then
         write(*,*)'please use complexmasses'//
     +        'or PS_scheme or FS_scheme'
         stop
      endif
      

      if(scheme.eq.5.and.cmpmass.le.0d0) then
         write(*,*)'MSbar scheme only designed for complexmasses'
c         stop
      endif

      if(scheme.eq.5.and.powheginput("#use-s2effin").gt.0d0) then
         write(*,*)"scheme.eq.5.and.powheginput(#use-s2effin).gt.0d0"
         write(*,*)"not compatible (5 means aMS,sw2MS)"
         stop
      endif
      
      if (cmpmass.eq.0) then
          complexmasses = .false.
          mw2 = ph_Wmass**2
          mz2 = ph_Zmass**2
          MSbar_rmw2_mu02=mw2
      else
         complexmasses = .true.
         mz2 = ph_Zmass**2 - ii*ph_Zmass*ph_Zwidth
         mw2 = ph_Wmass**2 - ii*ph_Wmass*ph_Wwidth
         if(powheginput("#use-s2effin").gt.0d0) then
            mw2=mz2*(1d0-powheginput("#use-s2effin"))
            ph_Wwidth=-dimag(mw2)/ph_Wmass ! but it should be irrelevant anyway...
         elseif(scheme.eq.5) then
            mw2=mz2*(1d0-MSbar_sw2_mu02)
            ph_Wwidth=-dimag(mw2)/ph_Wmass ! but it should be irrelevant anyway...
c     10/02     NEEDED for threshold evaluation in running routine
            MSbar_rmw2_mu02=dble(mw2)
            
         else
            mw2 = ph_Wmass**2 - ii*ph_Wmass*ph_Wwidth
         endif
      endif

      if(scheme.eq.5) then
         mw2_threshold_sw2=MSbar_rmw2_mu02 ! TBA
         if(powheginput("#MW_insw2_thr").gt.0d0) then
            mw2_threshold_sw2=powheginput("#MW_insw2_thr")**2
         endif
      endif


c.....mauro agfmz b
c     the value of MZ entering here is in the pole scheme and it contains the potential imaginaty part
c     we should redefine ph_wmass and mw2 (in this scheme it only appears in the loops)
c     sw2 is defined here and then propagated

       if(scheme.eq.4) then
!     needed below: to avoid issues with not-yet defined parameters, define locally alpha=alpha0/(1-dalpha(mz))
!     using hadronic running from HADR5n and the leptonic running
          
          
c          write(*,*)'***   scheme 4: a0->az ,gf,mz   ***'
c          write(*,*)'***   compute sw2 and mw2    ***',ph_zmass**2
c          call alphaZfroma0(alpha)

          sc4az=powheginput("#azinscheme4").gt.0d0
          if(sc4az) then
             call alphaZfroma0(alpha)
          else
             alpha=ph_alphaem
          endif
          
          
          xx=pi*alpha/(sqrt(2d0)*ph_gmu*mz2)
          sw2=0.5d0-sqrt(0.25d0-xx)
          cw2=0.5d0+sqrt(0.25d0-xx)
          sw=sqrt(sw2)
          cw=sqrt(cw2)
          mw2=pi*alpha/(sqrt(2d0)*ph_gmu*sw2)
          ph_Wmass=sqrt(dble(mw2))
          ph_Wwidth=-dimag(mw2)/ph_Wmass ! but it should be irrelevant anyway...

          
       endif
       
c.....mauro agfmz e                    

      
      mh2= ph_Hmass**2

      mw = sqrt(mw2)
      mz = sqrt(mz2)
      mh = sqrt(mh2)

      if(scheme.ne.4) then ! already defined
         cw = mw/mz
         cw2= cw*cw
         sw2= 1.d0-cw2
         sw = sqrt(sw2)
      endif

c.....mauro-dswren-b
      if(powheginput("#use-s2effin").gt.0d0) then
         sw2=powheginput("#use-s2effin")
         sw=sqrt(sw2)
         cw2=1d0-sw2
         cw=sqrt(cw2)
c.....mauro agfmz b     
         if(scheme.eq.4) then
            write(*,*)'the options scheme=4 and use-s2effin'
            write(*,*)'are not compatible, stop'
            stop
         endif
c.....mauro agfmz e
      elseif(scheme.eq.5) then
         sw2= MSbar_sw2_mu02
         cw2=1-sw2
         sw = sqrt(sw2)
         cw = sqrt(cw2)
      endif
c.....mauro-dswren-e


      
      sw4= sw2*sw2
      cw4= cw2*cw2

      ph_sthw2= 1d0 - mw2/mz2
      ph_sthw = sqrt(ph_sthw2)
      ph_cthw = sqrt(1-ph_sthw2)
c.....mauro agfmz b
      if(scheme.eq.4) then
         ph_sthw2= sw2 !
         ph_sthw = sw  !
         ph_cthw = cw  !
      endif
c.....mauro agfmz e      
c.....mauro-dswren-b
      if(powheginput("#use-s2effin").gt.0d0) then
         ph_sthw2 = powheginput("#use-s2effin")
         ph_sthw=sqrt(ph_sthw2)
         ph_cthw = sqrt(1-ph_sthw2)
      elseif(scheme.eq.5) then
         ph_sthw2 = MSbar_sw2_mu02
         ph_sthw=sqrt(ph_sthw2)
         ph_cthw = sqrt(1-ph_sthw2)
      endif
c.....mauro-dswren-e      

      
      ph_Zmass2 = ph_Zmass*ph_Zmass
      ph_Wmass2 = ph_Wmass*ph_Wmass
      ph_WmWw = ph_Wmass * ph_Wwidth
      ph_ZmZw = ph_Zmass * ph_Zwidth

c Alpha Thomson for radiation
      el2 = em_alpha*4.d0*pi
      alsu4pi = ph_alphaem/4d0/pi
      ph_unit_e = sqrt(4d0*pi*ph_alphaem)

      
*
* couplings of vectors to fermions
*
* given the expression (gv - ga gam_5) it is decomposed as 
*
* (gv - ga gam_5)= gm omega- + gp omega+ (see eqs. (a.14) and (a.15) 
* and comment after eq. (6.13) of arxiv:0709.1075 (denner fortschritte), 
* where omega- = (1 - gam_5)/2 and omega+ = (1 + gam_5)/2 (see eq. (2.9) 
* of arxiv:0709.1075). as a consequence
*
* gv= (gm+gp)/2
* ga= (gm-gp)/2
*
* gm= gv + ga
* gp= gv - ga
*
* using eq. (a.14) of arxiv:0709.1075 (Denner Fortschritte) 
* (in agreement (for the gfm couplings) with Dittmaier-Kramer prd65 073007) 
*

      gl(0)= (-0.5d0*cone - sw2 * ql)/sw/cw  !charged leptons
      gl(1) = -sw/cw*ql
      gn(0)= +0.5d0/sw/cw                    !neutrinos
      gn(1) = 0.d0
      gu(0)= (+0.5d0*cone - sw2 * qu)/sw/cw  !quarks
      gu(1) = -sw/cw*qu
      gd(0)= (-0.5d0*cone - sw2 * qd)/sw/cw
      gd(1) = -sw/cw*qd
      
      noqmasses=.false.
      noqmasses=powheginput("#mq_only_phot").gt.0d0
      if(noqmasses)then
         lmu2=0d0
         lmd2=0d0
         lmc2=0d0
         lms2=0d0
         lmb2=0d0
      else
         lmu2=mu2
         lmd2=md2
         lmc2=mc2
         lms2=ms2
         lmb2=mb2
      endif
      

      if(da_had_from_fit.gt.0.and.fit.gt.0) then
         write(*,*)'*When using dalpha_had from fit, we need***********'
         write(*,*)'*to tune the value of the masses (mu)**************'
         write(*,*)'*in such a way that a value of q (here mz) exists**'
         write(*,*)'*for which the perturbative expression is identical'
         write(*,*)'*to the one from the fits (needed formally for dZe*'
         write(*,*)'*if we compute it from Da(q2)+SigAA(q2)/q2 for a***'
         write(*,*)'*value of q2 in the perturbative region (here mz2)*'
         call tune_up_mass(mu)
         mu2=mu**2
         if(noqmasses)then
            lmu2=0d0 ! still enters the derivative
         else
            lmu2=mu2
         endif
         write(*,*)'using mu=',mu,'mu2=',mu2
      endif

      
      if (scheme.eq.0) then
          alpha   = dcmplx(ph_alphaem)
          el2_scheme = alpha*4d0*pi
      elseif (scheme.eq.1) then
          alpha   = dcmplx(ph_alpha_mz)
          el2_scheme = alpha*4d0*pi
c.....added for scheme 3 b          
       elseif (scheme.eq.3) then ! just to initialize it
          alpha   = dcmplx(ph_alpha_mz)
          el2_scheme = alpha*4d0*pi

          if(fermcoeff.le.0d0) then
             write(*,*)'scheme 3 should not be used'
             write(*,*)'if fermionic loops are removed'
             stop
          endif
          
c.....added for scheme 3 e
c.....mauro agfmz b
       elseif(scheme.eq.4) then
          write(*,*)'alpha',alpha
c          stop
          el2_scheme = alpha*4d0*pi
          
c.....mauro agfmz e
       elseif(scheme.eq.5) then
          if(MSbar_alpha_mu02.le.0d0) then
             call daMS_from_daOS(ph_Zmass**2,daMS)
             MSbar_alpha_mu02=ph_alphaem/(1d0-daMS)
          endif
          alpha   = dcmplx(MSbar_alpha_mu02)
          el2_scheme = alpha*4d0*pi
       else
          el2_scheme = ph_gmu * 8d0/sqrt(2d0)
     +               * ph_Wmass**2 * (1.d0-ph_Wmass**2/ph_Zmass**2)
c     el2_scheme = ph_gmu * 8d0/sqrt(2d0) * mw2 * sw2   !with cmplexmasses
c                                           this changes the tree-level overall
          alpha   = el2_scheme/4d0/pi
      endif




      if(scheme.eq.4) then
         write(*,*)'parameters initialized for the scheme a ,gmu,mz2'
         write(*,*)'a =',alpha,'gmu=',ph_gmu,'mz2=',mz2
         write(*,*)'derived quantites mw2=',mw2,'sw2=',sw2,'cw2=',cw2
         write(*,*)'consistency check            sw2=',1d0-mw2/mz2,
     +        'cw2=',mw2/mz2
      endif
      
c.....mauro agfmz e

      if(scheme.eq.5) then
         write(*,*)'================================================'
         write(*,*)'= using MSbar scheme for alpha and sw (not MZ) ='
         write(*,*)'= m02=',MSbarmu02
         write(*,*)'= corresponding alphamu0=',MSbar_alpha_mu02
         write(*,*)'= corresponding sw2     =',MSbar_sw2_mu02
         write(*,*)'= sw',sw
         write(*,*)'= cw',cw,cw2
         write(*,*)'= mz,mz2',mz,mz2
         write(*,*)'= mw,mw2',mw,mw2
         write(*,*)'================================================'
      endif

      
      write(*,*)'me,mm,mtl',me2,mm2,mtl2 
      write(*,*)'mu,md',mu2,md2 
      write(*,*)'mc,ms',mc2,ms2 
      write(*,*)'mt,mb',mt2,mb2
      write(*,*)'masses'
      write(*,*)'mw2',mw2
      write(*,*)'mz2',mz2
      write(*,*)'sw2',sw2
      write(*,*)'alpha',alpha
      end
*
*     subroutine for the conversion of sin2theta_eff (on-shell scheme) as input
*     to M_W for the calculation in the Powheg scheme with M_W as input parameter
*
      subroutine s2thetaeff_l(mh,mt,mz,s2effin,mwout)
      implicit none
      real*8 s2effin,mwout
      real*8 mh,mt,mz
      real*8 alphasmz
      real*8 lh,lh2,lh4,dh,dh2,dalphas_w,dalphas_s
      real*8 dt_w,dt2_w,lhdt_w,dt_s,dt2_s,dhdt_s,dz_w,dz_s
      real*8 ralpha,mwsum,s2sum
      real*8 ci(9)
      real*8 s2eff0
      real*8 di(10)
      real*8 mw0
*
*     Mw parameterization, coefficients as in 
*     Eqs. 63-64 of Freitas et al., NPB632 (2002) 189, hep-ph/0202131
*
c      data alphasmz/0.118d0/
      data mw0/80.3768d0/
      data ci/0.05619d0,0.009305d0,0.0005365d0,1.078d0,0.5236d0,
     +        0.0727d0,0.00544d0,0.0765d0,115.0d0/
*
*     s2eff parameterization, coefficients as in 
*     Eqs. 48-49 of Awramik, Czakon, Freitas, hep-ph/0608099, JHEP11 (2006) 048
*
      data s2eff0/0.2312527d0/
      data di/4.729d-4,2.07d-5,3.85d-6,-1.85d-6,2.07d-2,-2.851d-3,
     +     1.82d-4,-9.74d-6,3.98d-4,-6.55d-1/
      include 'pwhg_st.h'
      real * 8 pwhg_alphas
      external pwhg_alphas
      alphasmz  = pwhg_alphas(mz**2,st_lambda5MSB,st_nlight)

      
      lh= log(mh/100.d0)
      lh2= lh*lh
      lh4= lh2*lh2
      dt_w= (mt/174.3d0)**2 - 1.d0
      dt2_w= dt_w*dt_w
      lhdt_w= lh*dt_w
      dalphas_w= alphasmz/0.119d0 - 1.d0
      dz_w= mz/91.1875d0 - 1.d0
      
      dh= mh/100.d0
      dh2= dh*dh
      dt_s= (mt/178.d0)**2 - 1.d0
      dt2_s= dt_s*dt_s
      dalphas_s= alphasmz/0.117d0 - 1.d0
      dz_s= mz/91.1876d0 - 1.d0
*
      ralpha= 0.05924d0/0.05907d0
*
      mwsum= - ci(1) * lh
     +       - ci(2) * lh2
     +       + ci(3) * lh4
     +       + ci(5) * dt_w
     +       - ci(6) * dt2_w
     +       - ci(7) * lhdt_w
     +       - ci(8) * dalphas_w
     +       + ci(9) * dz_w
*
      s2sum= di(1) * lh
     +     + di(2) * lh2
     +     + di(3) * lh4
     +     + di(4) * (dh2 - 1.d0)
     +     + di(6) * dt_s
     +     + di(7) * dt2_s
     +     + di(8) * dt_s * (dh - 1.d0)
     +     + di(9) * dalphas_s
     +     + di(10) * dz_s
*
      mwout= mw0 + mwsum + ci(4)*(ralpha-1.d0)/ralpha
     +           + ci(4)/di(5)/ralpha*(-s2effin+s2eff0+s2sum)
*
      return
      end

      subroutine tune_up_mass(out)
      implicit none
      include 'pwhg_physpar.h'
      real*8 da_had_minus_pert,out,err
      external da_had_minus_pert
      real*8 mumin,mumax,tmp1,tmp2,y1,y2,y0
      integer i1,maxsteps
      parameter(maxsteps=1000)
      
      mumin=0.04d0
      mumax=md

c try bisection
      tmp1=mumin
      tmp2=mumax
      do i1=1,maxsteps
         y1=da_had_minus_pert(tmp1)
         y2=da_had_minus_pert(tmp2)

         if(y1*y2.eq.0) then
            if(y1.eq.0) then
               out=tmp1
               return
            else
               out=tmp2
               return
            endif
         endif
         
         if(y1*y2.gt.0d0) then
            write(*,*)' error in solving for mu',tmp1,tmp2,y1,y2
            stop
         endif
         y0=da_had_minus_pert(0.5d0*(tmp2+tmp1))
         if(y0*y1.lt.0d0) then
            tmp1=tmp1
            tmp2=0.5d0*(tmp2+tmp1)
            if(2*abs(tmp2-tmp1)/abs(tmp2+tmp1).le.1d-12) then
               out=0.5d0*(tmp2+tmp1)
               return
            endif
         else
            tmp1=0.5d0*(tmp2+tmp1)
            tmp2=tmp2
            if(2*abs(tmp2-tmp1)/abs(tmp2+tmp1).le.1d-12) then
               out=0.5d0*(tmp2+tmp1)
               return
            endif
         endif
      enddo
      
      end

      function da_had_minus_pert(muin)
      implicit none
      include 'mathx.h'
      include 'pwhg_em.h'
      include 'pwhg_physpar.h'
      real*8 da_had_minus_pert
      integer da_had_from_fit,fit
      common/cda_had/da_had_from_fit,fit
      complex*16 outu,outq0
      real*8 ddaah,muin

      call part_sigmaaat_u( dble(mz2)*cone,muin,outu)
      call part_sigmaaatp_u( zero,muin,outq0)
      call dalpha_had(dble(mz2),ddaah)
      
      da_had_minus_pert=ddaah
     +     +realpart(outu)/dble(mz2)-outq0

      end
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine alphaZfroma0(out)
      implicit none
      complex*16 out
      complex*16 piz,pi0
      real*8     pizh
      complex*16 s

      real*8 AMODQ2,qin,st2
      real*4 qin4,st24
      real*4 DER4,ERRDER4,DEG4,ERRDEG4
      real*8 DER ,ERRDER ,DEG ,ERRDEG
      
      include'mathx.h'
      include'pwhg_math.h'
      include'pwhg_physpar.h'
      include'PhysPars.h'

      complex*16 b0dsmeme  
      complex*16 b0dsmmmm  
      complex*16 b0dsmtlmtl
      complex*16 b0d0meme  
      complex*16 b0d0mmmm  
      complex*16 b0d0mtlmtl
      complex*16 b0pdsmeme 
      complex*16 b0pdsmmmm 
      complex*16 b0pdsmtlmtl


      
      s=ph_zmass**2*cone
      
      call b0reg(s,me2*cone,me2*cone   ,b0dsmeme  )
      call b0reg(s,mm2*cone,mm2*cone   ,b0dsmmmm  )
      call b0reg(s,mtl2*cone,mtl2*cone ,b0dsmtlmtl)
      call b0p0mm(me2*cone             ,b0d0meme  )
      call b0p0mm(mm2*cone             ,b0d0mmmm  )
      call b0p0mm(mtl2*cone            ,b0d0mtlmtl)

      
      piz=2.d0/3.d0*(
* sum over three charged leptons
     +             2.d0*ql**2*( - (s+2.d0*me2*cone)*b0dsmeme
     +                          + 2.d0*me2*b0d0meme + s/3.d0
     +                          - (s+2.d0*mm2*cone)*b0dsmmmm
     +                          + 2.d0*mm2*b0d0mmmm + s/3.d0
     +                          - (s+2.d0*mtl2*cone)*b0dsmtlmtl
     +                          + 2.d0*mtl2*b0d0mtlmtl + s/3.d0))

      call b0reg( 0d0*s,me2*cone,me2*cone   ,b0dsmeme  )
      call b0reg( 0d0*s,mm2*cone,mm2*cone   ,b0dsmmmm  )
      call b0reg( 0d0*s,mtl2*cone,mtl2*cone ,b0dsmtlmtl)
      call b0preg(0d0*s,me2*cone,me2*cone  ,b0pdsmeme )
      call b0preg(0d0*s,mm2*cone,mm2*cone  ,b0pdsmmmm )
      call b0preg(0d0*s,mtl2*cone,mtl2*cone,b0pdsmtlmtl)
      
      pi0= 2.d0/3.d0*(
*     sum over three charged leptons
     +        2.d0*ql*ql*( (-1.d0)*b0dsmeme - (s*0d0+2.d0*me2*cone)*b0pdsmeme
     +        + cone/3.d0 )
     +        +2.d0*ql*ql*( (-1.d0)*b0dsmmmm - (s*0d0+2.d0*mm2*cone)*b0pdsmmmm
     +        + cone/3.d0 )
     +        +2.d0*ql*ql*( (-1.d0)*b0dsmtlmtl
     +        -(s*0d0+2.d0*mtl2*cone)*b0pdsmtlmtl
     +        + cone/3.d0 ))


      piz=-piz*ph_alphaem/4d0/pi
      pi0=-pi0*ph_alphaem/4d0/pi
      
      AMODQ2=ABS(s)
      ST2=0.2322                !irrelevant for delta(alpha)
      QIN=SQRT(AMODQ2)
      QIN4=QIN
      ST24=ST2
      CALL HADR5n(QIN4,ST24,DER4,ERRDER4,DEG4,ERRDEG4)
      DER=DER4
      DEG=DEG4
      ERRDER=ERRDER4
      ERRDEG=ERRDEG4
      pizh=der

      out=cone*(dble(pi0)-dble(piz)/ph_zmass**2+pizh)

c      write(*,*)'dalpha        ',out
      out= ph_alphaem/(1d0-out)
c      write(*,*)'computed alpha',alpha

c      stop	! until debugged !!
      
      end
