c -*- Fortran -*-
      complex*16 MSbar_sazt0,MSbar_saztmz2,MSbar_saatp0,
     +      MSbar_swtmw2,MSbar_szztpmz2
      complex*16 MSbar_delzuu,MSbar_delzdd,MSbar_delzbb,MSbar_delzll
      complex*16 MSbar_delswow,MSbar_delze,MSbar_delzz,MSbar_delza,
     +      MSbar_delaz,MSbar_delaa 
      common/MSbarselfY/MSbar_sazt0,MSbar_saztmz2,MSbar_saatp0,
     +      MSbar_swtmw2,MSbar_szztpmz2
      common/MSbarextWFCT/MSbar_delzuu(0:1),MSbar_delzdd(0:1),MSbar_delzbb(0:1),MSbar_delzll(0:1)
      common/MSbarintCT/MSbar_delswow,MSbar_delze,MSbar_delzz,MSbar_delza,
     +      MSbar_delaz,MSbar_delaa

      complex*16 MSB0
      common/MSscalarintegrals/MSB0
      save  /MSscalarintegrals/
      
      real*8 MSbarscale2,MSbarmu02,MSbar_alpha_mu02,MSbar_sw2_mu02,MSbar_rmw2_mu02
      common/CMSbarscale2/MSbarscale2,MSbarmu02,MSbar_alpha_mu02,MSbar_sw2_mu02,MSbar_rmw2_mu02

      save /CMSbarscale2/
      
      save /MSbarextWFCT/
      save /MSbarselfY/
      save /MSbarintCT/

      integer decouplflag
      logical decouplemt,decouplemw,thresholdcorrs
      common/cMSdecouple/decouplemt,decouplemw,thresholdcorrs,decouplflag
      save /cMSdecouple/


      real*8  mw2_threshold_sw2
      common/cmw2_threshold_sw2/mw2_threshold_sw2
      save  /cmw2_threshold_sw2/

      real*8 alpha_th_sx,alpha_th_dx
      common/alpha_at_threshold/alpha_th_sx(3),alpha_th_dx(3)
      save /alpha_at_threshold/
c     mauro added 2/5/2022
      real*8 lam1,lam2,lam3,lam4,nqsigma
      common/lams/lam1(3),lam2(3),lam3(3),lam4(3),nqsigma(3)
      save /lams/

      real*8 alpha_pars
      common/calpha_pars/alpha_pars(3,8)
      save /calpha_pars/
      
      logical excludeHOrun
      common/cexcludeHOrun/excludeHOrun
      save  /cexcludeHOrun/

      real*8 minmass2,alphamin,alphasmin
      common/cmins/minmass2,alphamin,alphasmin
      save  /cmins/

      integer maxitermin
      real*8 tolerance
      parameter(maxitermin=1000000)
      parameter(tolerance=1d-18)
