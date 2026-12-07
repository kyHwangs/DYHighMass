      subroutine setreal(p,fermion_flav,amp2)
      implicit none
      include 'nlegborn.h'
*
      real * 8 p(0:3,nlegreal)
      real * 8 pp(0:3,nlegreal)
      integer fermion_flav(nlegreal)
      real * 8 amp2

      integer tmp
      integer fflav(nlegreal)
      real * 8 const
*
      logical dyqedonly_noIF
      common/qed_noIF/dyqedonly_noIF
*

      if (     fermion_flav(1).ne.22
     &    .and.fermion_flav(2).ne.22
     &    .and.fermion_flav(nlegreal).ne.22) then


          call setreal_st(p,fermion_flav,amp2)


      else

          pp = p
          fflav = fermion_flav

          const = 1d0

*

          if (fermion_flav(1).eq.22) then
                  
             write(*,*)'gamma-ind not yet allowed'
             write(*,*)'please change the condition'
             write(*,*)'to turn on the real16 matel'
             stop
              pp(:,1) = -p(:,5)
              pp(:,5) = -p(:,1)

              fflav(5) = fermion_flav(1)
              fflav(1) = -fermion_flav(5)

              ! the 3 comes from the colour
              const = -3d0

          elseif (fermion_flav(2).eq.22) then
             write(*,*)'gamma-ind not yet allowed'
             write(*,*)'please change the condition'
             write(*,*)'to turn on the real16 matel'
             stop
                  
              pp(:,2) = -p(:,5)
              pp(:,5) = -p(:,2)

              fflav(5) = fermion_flav(2)
              fflav(2) = -fermion_flav(5)

              ! the 3 comes from the colour
              const = -3d0

          endif

          if(dyqedonly_noIF) then
             call setreal_ew_no_IFSR(pp,fflav,amp2)
          else
             call setreal_ew(pp,fflav,amp2)
          endif
          amp2 = const*amp2

      endif

*
      end

*

      subroutine setreal_st(p,rflav,amp2real)
      implicit none
      include 'nlegborn.h'
      include 'pwhg_flst.h'
      include 'pwhg_math.h'
      include 'pwhg_st.h'
      real * 8 p(0:3,nlegreal)
      real * 16 p16(0:3,nlegreal)
      integer rflav(nlegreal)
      real * 8 amp2real

      real * 8 charge(-5:5)
      data charge
     #     / 0.33333333333333333333d0, !   1d0/3
     #      -0.66666666666666666667d0, !  -2d0/3
     #       0.33333333333333333333d0, !   1d0/3 
     #      -0.66666666666666666667d0, !   -2d0/3
     #       0.33333333333333333333d0, !   1d0/3 
     #       0d0,                      !   0d0   
     #      -0.33333333333333333333d0, !   -1d0/3
     #       0.66666666666666666667d0, !   2d0/3   
     #      -0.33333333333333333333d0, !   -1d0/3
     #       0.66666666666666666667d0, !   2d0/3 
     #      -0.33333333333333333333d0/ !   -1d0/3

      real *8 amp2,ploc(0:3,nlegreal)

      integer i,mu,iii(nlegreal)
      integer ferm_type(nlegreal)
      real * 8 ferm_charge(nlegreal)

c     vector boson id and decay
      integer vdecaymode
      common/cvecbos/vdecaymode

      logical check,cond
      parameter (check=.false.)

      integer ini
      data ini/0/
      save ini

      real*8 powheginput
      external powheginput

      real*8 mlep2
      common/leptmass/mlep2
      
      real*16 ml2,deltae,amp216
      real*8 cutoff,vvv(0:3),tmp1,tmp2
      save   cutoff
      logical quadprec
      

      
      if(ini.eq.0)then
         ini=1
         cutoff=powheginput("#qpreccutoff")
         if(cutoff.le.0d0) cutoff=1d-6
      endif
      do i=1,nlegreal
         iii(i)=rflav(i)
         do mu=0,3
            ploc(mu,i)=p(mu,i)
         enddo
      enddo

      if(check) then
         do mu=0,3
            if(
     $dabs(ploc(mu,1)+ploc(mu,2)-ploc(mu,3)-ploc(mu,4)-ploc(mu,5))
     $.gt.1d-6) then
               write(*,*) 'momentum non conservation in setreal'
               stop
            endif
         enddo
         if(iii(3).le.0.or.iii(4).ge.0) then
            write(*,*) 'Error in setreal 1'
            stop
         endif
      endif
      vvv(:)=ploc(:,1)+ploc(:,5)
      tmp1=vvv(0)**2-vvv(1)**2-vvv(2)**2-vvv(3)**2
      vvv(:)=ploc(:,2)+ploc(:,5)
      tmp2=vvv(0)**2-vvv(1)**2-vvv(2)**2-vvv(3)**2
      
      quadprec=.false.
      if(tmp1.le.cutoff.or.tmp2.le.cutoff) then
         quadprec=.true.
         ml2 = mlep2*1.q0
         p16=ploc*1q0
         p16(1:2,1) = 0q0
         p16(1:2,2) = 0q0
         p16(1:3,4) =  p16(1:3,1)+p16(1:3,2)-p16(1:3,3)-p16(1:3,5)
c     Mass shell
         p16(0,5) = sqrt( p16(1,5)**2+ p16(2,5)**2 +p16(3,5)**2)
         p16(0,3) = sqrt(p16(1,3)**2+p16(2,3)**2+p16(3,3)**2+ml2)
         p16(0,4) = sqrt(p16(1,4)**2+p16(2,4)**2+p16(3,4)**2+ml2)
         p16(0,1) = abs(p16(3,1))
         p16(0,2) = abs(p16(3,2))
c     energy conservation by rescaling initial momenta.
c     fix electron on mass shell and iterate 4 times
         deltae = (p16(0,5) + p16(0,3) + p16(0,4))/(p16(0,1)+p16(0,2))
         p16(:,1) = deltae * p16(:,1)
         p16(:,2) = deltae * p16(:,2)
         
         deltae = p16(0,1)+p16(0,2)-(p16(0,5) + p16(0,3) + p16(0,4))
         if(abs(deltae/(p16(0,1)+p16(0,2))).gt.1q-25) then
            write(*,*) ' worry: momentum not conserved!'
            write(*,*) deltae/(p16(0,1)+p16(0,2))
            call exit(-1)
         endif
      endif
      ferm_type(3) = +1
      ferm_type(4) = -1

      if(mod(vdecaymode,2).eq.1) then
         ferm_charge(3) = -1d0
         ferm_charge(4) = +1d0
      elseif(mod(vdecaymode,2).eq.0) then
         ferm_charge(3) = 0d0
         ferm_charge(4) = 0d0
      else
         write(*,*) 'Error in vdecaymode in setreal'
         stop
      endif

      if((iii(1)+iii(2).eq.0).and.(iii(1)*iii(2).ne.0)) then
c     q q -> e- e+ g
         cond=.false.
         if((iii(1).eq.1).or.(iii(1).eq.3).or.(iii(1).eq.5)) then
c     d d~ -> Z g
            ferm_charge(1) = charge(1)
            ferm_charge(2) = charge(-1)
            ferm_charge(5) = 0d0
            ferm_type(1) = 1
            ferm_type(2) = -1
            ferm_type(5) = 0
            cond=.true.
         elseif((iii(1).eq.-1).or.(iii(1).eq.-3).or.(iii(1).eq.-5)) then
c     d~ d -> Z g
            ferm_charge(1) = charge(-1)
            ferm_charge(2) = charge(1)
            ferm_charge(5) = 0d0
            ferm_type(1) = -1
            ferm_type(2) = 1
            ferm_type(5) = 0
            cond=.true.
         elseif((iii(1).eq.2).or.(iii(1).eq.4)) then
c     u u~ -> Z g
            ferm_charge(1) = charge(2)
            ferm_charge(2) = charge(-2)
            ferm_charge(5) = 0d0
            ferm_type(1) = 1
            ferm_type(2) = -1
            ferm_type(5) = 0
            cond=.true.
         elseif((iii(1).eq.-2).or.(iii(1).eq.-4)) then
c     u~ u -> Z g
            ferm_charge(1) = charge(-2)
            ferm_charge(2) = charge(2)
            ferm_charge(5) = 0d0
            ferm_type(1) = -1
            ferm_type(2) = 1
            ferm_type(5) = 0
            cond=.true.
         endif
         
         if(cond) then

            if(quadprec) then
               call q_aq_to_l_al_g16(p16,ferm_type,ferm_charge,amp216)
               amp2=dble(amp216)
            else
               call q_aq_to_l_al_g(ploc,ferm_type,ferm_charge,amp2)         
            endif

         else
            write(*,*) 'Error in setreal 2'
            stop
         endif

      elseif((iii(1).eq.0).and.(iii(2).eq.iii(5))) then
c     g q -> e- e+ q
         cond=.false.
         if((iii(2).eq.1).or.(iii(2).eq.3).or.(iii(2).eq.5)) then
c     g d -> Z d
            ferm_charge(1) = 0d0
            ferm_charge(2) = charge(1)
            ferm_charge(5) = charge(1)
            ferm_type(1) = 0
            ferm_type(2) = 1
            ferm_type(5) = 1
            cond=.true.
         elseif((iii(2).eq.-1).or.(iii(2).eq.-3).or.(iii(2).eq.-5)) then
c     g d~ -> Z d~
            ferm_charge(1) = 0d0
            ferm_charge(2) = charge(-1)
            ferm_charge(5) = charge(-1)
            ferm_type(1) = 0
            ferm_type(2) = -1
            ferm_type(5) = -1   
            cond=.true.
         elseif((iii(2).eq.2).or.(iii(2).eq.4)) then
c     g u -> Z u
            ferm_charge(1) = 0d0
            ferm_charge(2) = charge(2)
            ferm_charge(5) = charge(2)
            ferm_type(1) = 0
            ferm_type(2) = 1
            ferm_type(5) = 1
            cond=.true.
         elseif((iii(2).eq.-2).or.(iii(2).eq.-4)) then
c     g u~ -> Z u~
            ferm_charge(1) = 0d0
            ferm_charge(2) = charge(-2)
            ferm_charge(5) = charge(-2)
            ferm_type(1) = 0
            ferm_type(2) = -1
            ferm_type(5) = -1            
            cond=.true.
         endif
         if(cond) then
            if(quadprec) then
               call g_q_to_l_al_q16(p16,ferm_type,ferm_charge,amp216)
               amp2=dble(amp216)
            else
               call g_q_to_l_al_q(ploc,ferm_type,ferm_charge,amp2)
            endif

         else
            write(*,*) 'Error in setreal 3'
            stop
         endif
         
      elseif((iii(2).eq.0).and.(iii(1).eq.iii(5))) then
c     q g -> e- e+ q
         cond=.false.
         if((iii(1).eq.1).or.(iii(1).eq.3).or.(iii(1).eq.5)) then
c     d g -> Z d
            ferm_charge(2) = 0d0
            ferm_charge(1) = charge(1)
            ferm_charge(5) = charge(1)
            ferm_type(2) = 0
            ferm_type(1) = 1
            ferm_type(5) = 1
            cond=.true.
         elseif((iii(1).eq.-1).or.(iii(1).eq.-3).or.(iii(1).eq.-5)) then
c     d~ g -> Z d~
            ferm_charge(2) = 0d0
            ferm_charge(1) = charge(-1)
            ferm_charge(5) = charge(-1)
            ferm_type(2) = 0
            ferm_type(1) = -1
            ferm_type(5) = -1
            cond=.true.
         elseif((iii(1).eq.2).or.(iii(1).eq.4)) then
c     u g  -> Z u
            ferm_charge(2) = 0d0
            ferm_charge(1) = charge(2)
            ferm_charge(5) = charge(2)
            ferm_type(2) = 0
            ferm_type(1) = 1
            ferm_type(5) = 1
            cond=.true.
         elseif((iii(1).eq.-2).or.(iii(1).eq.-4)) then
c     u~ g -> Z u~
            ferm_charge(2) = 0d0
            ferm_charge(1) = charge(-2)
            ferm_charge(5) = charge(-2)
            ferm_type(2) = 0
            ferm_type(1) = -1
            ferm_type(5) = -1   
            cond=.true.
         endif
         if(cond) then

            if(quadprec) then
               call q_g_to_l_al_q16(p16,ferm_type,ferm_charge,amp216)
               amp2=dble(amp216)
            else
               call q_g_to_l_al_q(ploc,ferm_type,ferm_charge,amp2)
            endif
            
         else
            write(*,*) 'Error in setreal 4'
            stop
         endif

      else
         write(*,*) 'Error in setreal 5'
         stop
      endif

      amp2real=amp2

c     cancel as/(2pi) associated with amp2. It will be put back by real_ampsq
      amp2real = amp2real/(st_alpha/(2*pi))

      end




c this subroutine compute the Born amplitude for the process
c q(p1) aq(p2) -> Z(p3+p4) g(p5)  con Z -> f(p3) af(p4) 
c NUMERICALLY, with the bra/ket formalism, not by squaring the analytic 
c amplitude
c It gets the matrix p with all the momenta and gives   
c the amplitude squared (amp2) averaged over initial 
c polarization     
c
c         q  --->----------->------ g
c                     |
c                     |            f
c                     |          /  
c         aq ---<-----/\/\/\/\/\/
c                       Z/gamma \
c                                \ af
c     ferm_type = 1 fermion
c     ferm_type = -1 antifermion
c     fermion_charge = +2/3, -1/3, -2/3, +1/3

      subroutine q_aq_to_l_al_g(pphy,fermion_type,fermion_charge,
     #     amp2)
   
      implicit none
      include 'PhysPars.h'
      include 'pwhg_math.h'  
      include 'mathx.h'  
      include 'pwhg_st.h'  
      include 'nlegborn.h'  
      include 'pwhg_physpar.h'  
c the nleg 4-momentum vectors
c p(i,1) is the i-th component of vector p1...   
      integer fermion_type(nlegreal)
      real * 8 fermion_charge(nlegreal)
      real * 8 pphy(0:3,nlegreal)
      real * 8 amp2
*
      real*8 mlep2
      common/leptmass/mlep2
*
      real * 8 dotp
      external dotp
*
      real * 8 p1(0:3),p2(0:3),k1(0:3),k2(0:3),k(0:3)
      integer nu,i
      real * 8 p(0:3,nlegreal)
      real * 8 ferm_charge(nlegreal)
      integer ferm_type(nlegreal)
      integer utype_q,utype_f
      real * 8 q_q,v_q,a_q,q_f,v_f,a_f
      real*8 qq2,ql2
      real*8 ml2,ml4
      complex*16 glm,glmd,glp,glpd
      complex*16 gqm,gqmd,gqp,gqpd
      complex*16 glm2,glp2
      complex*16 gqm2,gqp2
      real*8 tmp
      real*8 s,sp,t,u
      real*8 s2,u2
      real*8 k1k,k2k,p1k,p2k
      real*8 p1k2,p2k2
      complex*16 densp,denspd,densp2,denspg

      integer ifirst
      data ifirst /0/
      save ifirst
      save glm,glp,glmd,glpd,glm2,glp2

      if (ifirst.eq.0) then
          ifirst = 1

          if (ql.ne.0d0) then
              glm = gl(0)
              glp = gl(1)
          else
              glm = gn(0)
              glp = gn(1)
          endif
          glmd = conjg(glm)
          glpd = conjg(glp)
          glm2 = glm*glmd
          glp2 = glp*glpd

          ml2 = mlep2
          ml4 = ml2*ml2
      endif


      if(scheme.eq.5) then
         if (ql.ne.0d0) then
            glm = gl(0)
            glp = gl(1)
         else
            glm = gn(0)
            glp = gn(1)
         endif
         glmd = conjg(glm)
         glpd = conjg(glp)
         glm2 = glm*glmd
         glp2 = glp*glpd
      endif
      if ((fermion_type(3).ne.1).and.(fermion_type(4).ne.-1)) then
         write(*,*) 'ERROR: this subroutine deals only with Z decay'
         stop
      endif
     

c  copy of local variables
      do i=1,nlegreal
         do nu=0,3
            p(nu,i) = pphy(nu,i)
         enddo
         ferm_charge(i) = fermion_charge(i)
         ferm_type(i) = fermion_type(i)
      enddo

c exchance particle 1 and 2
      if (ferm_type(1).eq.-1) then
        if (ferm_type(2).eq.1) then
            call exchange_momenta(p(0,1),p(0,2))
            tmp = ferm_charge(1)
            ferm_charge(1)=-ferm_charge(2)
            ferm_charge(2)=-tmp
            tmp = ferm_type(1)
            ferm_type(1)=ferm_type(2)
            ferm_type(2)=tmp
         else
            write(*,*) 'Error in the type of the quark 1-2'
            stop
         endif
      endif

c utype = +1 if this is an up-type quark (u,c,ubar,cbar)
c utype = -1 otherwise
      if (abs(ferm_charge(1)).eq.2d0/3) then
         utype_q = +1
         q_q = 2d0/3
      elseif (abs(ferm_charge(1)).eq.1d0/3) then
         utype_q = -1
         q_q = -1d0/3
      else
         write(*,*) 'What charge is this??', ferm_charge(1)
         stop
      endif

                 
      if (abs(ferm_charge(3)).eq.1d0) then
         utype_f = -1
         q_f = -1d0
      elseif (abs(ferm_charge(3)).eq.0d0) then
         utype_f = +1
         q_f = 0d0
      elseif (abs(ferm_charge(3)).eq.1d0/3) then
         utype_f = -1
         q_f = -1d0/3
      elseif (abs(ferm_charge(3)).eq.2d0/3) then
         utype_f = +1
         q_f = 2d0/3
      else
         write(*,*) 'What charge is this??',ferm_charge(3)
         stop
      endif

      ql = q_f
      qq = q_q
      
      if (abs(qq).eq.1d0/3d0) then
          gqm = gd(0)
          gqp = gd(1)
          qq = -1d0/3d0
      else
          gqm = gu(0)
          gqp = gu(1)
          qq = 2d0/3d0
      endif

      qq2 = qq*qq
      ql2 = ql*ql
      gqmd = conjg(gqm)
      gqpd = conjg(gqp)

      gqm2 = gqm*gqmd
      gqp2 = gqp*gqpd

      p1 = p(:,1)
      p2 = p(:,2)

      k1=p(:,3)
      k2=p(:,4)
      k=p(:,5)

      p1k=dotp(p1,k)
      p2k=dotp(p2,k)
      k1k=dotp(k1,k)
      k2k=dotp(k2,k)

      p1k2 = p1k**2
      p2k2 = p2k**2

      s =  2d0*dotp(p1,p2)
      t = -2d0*dotp(p1,k1) + ml2
      u = -2d0*dotp(p2,k1) + ml2
      sp = 2d0*dotp(k1,k2) + 2d0*ml2

      s2 = s**2
      u2 = u**2

      densp = 1d0/(sp  - ph_Zmass2 + ii*ph_ZmZw)
      denspd = dconjg(densp)
      densp2 = densp*denspd
      denspg = 1d0/sp


      amp2 =   (4*(-(densp2*((glmd*glp + glm*glpd)*(gqm2 + gqp2)*ml2*
     -            (-2*(p1k2 + p2k2) + 2*(p1k + p2k)*s - s2) + 
     -           glm2*(gqp2*(ml4*s + 
     -                t*(2*p1k2 + 2*p2k2 + 2*p1k*(p2k - s) + s2 + 
     -                    p2k*(-3*s + t)) + 
     -             (p1k*(-2*p2k + s - t) + (-p2k + s)*t)*u + p1k*u2 - 
     -                 ml2*(2*p1k2 + 2*p2k2 + p2k*(-3*s + t - u) - 
     -                    p1k*(s + t - u) + s*(s + t + u)) + 
     -                k1k*(4*p2k2 + 2*ml2*(p1k + p2k - s) - 2*p1k*t - 
     -                    2*p2k*(2*s + u) + s*(s + t + u))) + 
     -              gqm2*(ml4*s + p2k*t*(-2*p1k + s + t) + 
     -                 (2*p1k2 + 2*p2k2 + p1k*(2*p2k - 3*s - t) + 
     -                    s*(s + t) - p2k*(2*s + t))*u + p1k*u2 + 
     -                 k1k*(4*p1k2 + 2*ml2*(p1k + p2k - s) - 
     -                    2*p1k*(2*s + t) - 2*p2k*u + s*(s + t + u)) - 
     -                 ml2*(2*p1k2 + 2*p2k2 + p1k*(-3*s - t + u) - 
     -                    p2k*(s - t + u) + s*(s + t + u)))) + 
     -           glp2*(gqm2*(ml4*s + 
     -                t*(2*p1k2 + 2*p2k2 + 2*p1k*(p2k - s) + s2 + 
     -                    p2k*(-3*s + t)) + 
     -             (p1k*(-2*p2k + s - t) + (-p2k + s)*t)*u + p1k*u2 - 
     -                 ml2*(2*p1k2 + 2*p2k2 + p2k*(-3*s + t - u) - 
     -                    p1k*(s + t - u) + s*(s + t + u)) + 
     -                k1k*(4*p2k2 + 2*ml2*(p1k + p2k - s) - 2*p1k*t - 
     -                    2*p2k*(2*s + u) + s*(s + t + u))) + 
     -              gqp2*(ml4*s + p2k*t*(-2*p1k + s + t) + 
     -                 (2*p1k2 + 2*p2k2 + p1k*(2*p2k - 3*s - t) + 
     -                    s*(s + t) - p2k*(2*s + t))*u + p1k*u2 + 
     -                 k1k*(4*p1k2 + 2*ml2*(p1k + p2k - s) - 
     -                    2*p1k*(2*s + t) - 2*p2k*u + s*(s + t + u)) - 
     -                 ml2*(2*p1k2 + 2*p2k2 + p1k*(-3*s - t + u) - 
     -                    p2k*(s - t + u) + s*(s + t + u)))))) - 
     -      denspg*qq*(2*denspg*qq*
     -          (2*ml4*s + t*
     -        (2*p1k2 + 2*p2k2 - 2*p1k*s + s2 + 2*p2k*(-s + t)) + 
     -           (2*p1k2 + 2*p2k2 - 2*p1k*(s + t) - 2*p2k*(s + t) + 
     -               s*(s + 2*t))*u + 2*p1k*u2 + 
     -            2*k1k*(2*p1k2 + 2*p2k2 + 2*ml2*(p1k + p2k - s) - 
     -          2*p2k*s + s2 + s*t - 2*p1k*(s + t) - 2*p2k*u + s*u) - 
     -            2*ml2*(4*p1k2 + 4*p2k2 + p2k*(-4*s + t - u) + 
     -               p1k*(-4*s - t + u) + s*(2*s + t + u))) + 
     -         densp*ql*(glp*(gqp*
     -                (ml4*s + 
     -                  (2*p1k - s - t)*(2*k1k*p1k - k1k*s - p2k*t) + 
     -                  (2*p1k2 - 2*k1k*p2k + 2*p1k*p2k + 2*p2k2 + 
     -                     k1k*s - 3*p1k*s - 2*p2k*s + s2 - 
     -                     (p1k + p2k - s)*t)*u + p1k*u2) + 
     -               gqm*(ml4*s + 2*p1k2*t + 
     -                  t*(2*p2k2 + p2k*(-3*s + t - u) + s*(s + u)) + 
     -                p1k*(2*p2k*(t - u) + s*(-2*t + u) + u*(-t + u)) + 
     -                  k1k*(4*p2k2 - 2*p1k*t - 2*p2k*(2*s + u) + 
     -                     s*(s + t + u)))) + 
     -            glm*(gqm*(ml4*s + 
     -                  (2*p1k - s - t)*(2*k1k*p1k - k1k*s - p2k*t) + 
     -                  (2*p1k2 - 2*k1k*p2k + 2*p1k*p2k + 2*p2k2 + 
     -                     k1k*s - 3*p1k*s - 2*p2k*s + s2 - 
     -                     (p1k + p2k - s)*t)*u + p1k*u2) + 
     -               gqp*(ml4*s + 2*p1k2*t + 
     -                  t*(2*p2k2 + p2k*(-3*s + t - u) + s*(s + u)) + 
     -                p1k*(2*p2k*(t - u) + s*(-2*t + u) + u*(-t + u)) + 
     -                  k1k*(4*p2k2 - 2*p1k*t - 2*p2k*(2*s + u) + 
     -                     s*(s + t + u))))) + 
     -         denspd*ql*(glpd*
     -             (gqpd*(ml4*s + 
     -                  (2*p1k - s - t)*(2*k1k*p1k - k1k*s - p2k*t) + 
     -                  (2*p1k2 - 2*k1k*p2k + 2*p1k*p2k + 2*p2k2 + 
     -                     k1k*s - 3*p1k*s - 2*p2k*s + s2 - 
     -                     (p1k + p2k - s)*t)*u + p1k*u2) + 
     -               gqmd*(ml4*s + 2*p1k2*t + 
     -                  t*(2*p2k2 + p2k*(-3*s + t - u) + s*(s + u)) + 
     -                p1k*(2*p2k*(t - u) + s*(-2*t + u) + u*(-t + u)) + 
     -                  k1k*(4*p2k2 - 2*p1k*t - 2*p2k*(2*s + u) + 
     -                     s*(s + t + u)))) + 
     -            glmd*(gqmd*(ml4*s + 
     -                  (2*p1k - s - t)*(2*k1k*p1k - k1k*s - p2k*t) + 
     -                  (2*p1k2 - 2*k1k*p2k + 2*p1k*p2k + 2*p2k2 + 
     -                     k1k*s - 3*p1k*s - 2*p2k*s + s2 - 
     -                     (p1k + p2k - s)*t)*u + p1k*u2) + 
     -               gqpd*(ml4*s + 2*p1k2*t + 
     -                  t*(2*p2k2 + p2k*(-3*s + t - u) + s*(s + u)) + 
     -                p1k*(2*p2k*(t - u) + s*(-2*t + u) + u*(-t + u)) + 
     -                  k1k*(4*p2k2 - 2*p1k*t - 2*p2k*(2*s + u) + 
     -                     s*(s + t + u))))))))/(p1k*p2k)

      if (amp2.lt.0d0) amp2 = -amp2
      amp2 = amp2* el2_scheme*dconjg(el2_scheme) * (4*pi*st_alpha)
c     1/4 from average over initial-state polarization
c     1/nc^2 * nc = 1/nc from average over initial-state colors and sum over 
c     quark colors 
      amp2=  amp2*CF/4d0/nc

      end



CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C AMPLITUDES RELATES BY CROSSING:
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC

c this subroutine compute the born amplitude for the process
c q(p1) g(p2) -> Z(p3+p4) q(p5)  con Z -> l-(p3) l+(p4) 
c NUMERICALLY, with the bra/ket formalism, not by squaring the analytic 
c amplitude. This amplitude is obtained by crossing the formula for 
c q_aq_to_l_al_g
      
      subroutine q_g_to_l_al_q(pphy,fermion_type,fermion_charge,
     #     amp2)
      implicit none
      integer nleg
      parameter (nleg=5)
      integer fermion_type(nleg)
      real * 8 fermion_charge(nleg)
      real * 8 pphy(0:3,nleg)
      real * 8 pp(0:3,nleg), ferm_charge(nleg)
      integer ferm_type(nleg)
      real * 8 amp2
      integer mu,i


      do i = 1,nleg
         do mu=0,3
            pp(mu,i) = pphy(mu,i)
         enddo
         ferm_charge(i) = fermion_charge(i)
         ferm_type(i) = fermion_type(i)
      enddo

      do mu=0,3
c     exchange initial gluon <-> final quark
         pp(mu,5) = -pphy(mu,2)
         pp(mu,2) = -pphy(mu,5)
      enddo
      
c no useful information is in ferm_type(2) or ferm_charge(2), 
c since it's the gluon, BEFORE the following exchange
      ferm_type(2) = -ferm_type(5)
c NOTE the MINUS sign     !!!
      ferm_charge(2) = -ferm_charge(5)

c     if the following two lines are missing 
      ferm_type(5)=0
      ferm_charge(5)=0d0 
c     ferm_type(5) and ferm_charge(5) don't contain
c     their correct values, but this does not affect 
c     the correct call of
      
      call q_aq_to_l_al_g(pp,ferm_type,ferm_charge,
     #     amp2)

c     correct for color average
      amp2 = amp2 * 3d0/8d0

      end


ccccccccccccccccccccccccccccccccccccccccccccc
c this subroutine compute the Born amplitude for the process
c g(p1) q(p2) -> Z(p3+p4) q(p5)   con Z -> l-(p3) l+(p4) 
c NUMERICALLY, with the bra/ket formalism, not by squaring the analytic 
c amplitude. This amplitude is obtained by crossing the formula for 
c q_aq_to_l_al_g


      subroutine g_q_to_l_al_q(pphy,fermion_type,fermion_charge,
     #     amp2)
      
      implicit none
      integer nleg
      parameter (nleg=5)
      integer fermion_type(nleg)
      real * 8 fermion_charge(nleg)
      real * 8 pphy(0:3,nleg)
      real * 8 pp(0:3,nleg), ferm_charge(nleg)
      integer ferm_type(nleg)
      real * 8 amp2
      integer mu,i


      do i = 1,nleg
         do mu=0,3
            pp(mu,i) = pphy(mu,i)
         enddo
         ferm_charge(i) = fermion_charge(i)
         ferm_type(i) = fermion_type(i)
      enddo

      do mu=0,3
c     exchange initial gluon <-> final quark
         pp(mu,5) = -pphy(mu,1)
         pp(mu,1) = -pphy(mu,5)
      enddo
      
c no useful information is in ferm_type(1) or ferm_charge(1), 
c since it's the gluon, BEFORE the following exchange
      ferm_type(1) = -ferm_type(5)
c NOTE the MINUS sign!!!
      ferm_charge(1) = -ferm_charge(5)

          
      call q_aq_to_l_al_g(pp,ferm_type,ferm_charge,
     #     amp2)
      
c     correct for color average
      amp2 = amp2 *3d0/8d0
     
      end
*
**
*
      subroutine setreal_ew(p,fermion_flav,amp2)
      implicit none
      include 'nlegborn.h'
      include 'PhysPars.h'
      include 'pwhg_st.h'
      include 'pwhg_kn.h'
      include 'pwhg_physpar.h'
      include 'pwhg_math.h'
      include 'mathx.h'
*
c.....mauro-pair b
      include 'pwhg_em.h'
      real*8 running_el2
c.....mauro-pair e      

      
      real * 8 p(0:3,nlegreal)
      integer fermion_flav(nlegreal)
      real * 8 amp2
*

      real*8 mlep2
      common/leptmass/mlep2

*
      real*8 dotp
      external dotp
      
      real*8 chargeofparticle_local
      external chargeofparticle_local

      complex*16 e_
      external e_
*
      real*8 p1(0:3),p2(0:3),p3(0:3),p4(0:3),k(0:3),vv(0:3)
      real*8 ss
      real*8 megammin

      integer ifirst
      data ifirst /0/
      save ifirst

      real*8 mlx,mlx2
      save   mlx,mlx2

      complex*16 ee,ep1p2p3k
      real*8 cl,cq

      save cl
      

      real*8 cutoff,powheginput
      external powheginput
      save   cutoff

      real*8 qqadd

      complex*16 DDZFSR,DDZISR,matel
      real*8 DDAFSR,DDAISR,d1k,d2k,d3k,d4k
      complex*16 CDZFSR,CDZISR
      real*8 CDAFSR,CDAISR;

      complex*16 dczlp,dczlm
      complex*16 cczlp,cczlm
      complex*16 dczqp,dczqm
      complex*16 cczqp,cczqm

      save dczlp,dczlm
      save cczlp,cczlm
      
      real*8 p1p2,p1p3,p1p4,p1k
      real*8 p2p1,p2p3,p2p4,p2k
      real*8 p3p1,p3p2,p3p4,p3k
      real*8 p4p1,p4p2,p4p3,p4k
      real*8 kp1,kp2,kp3,kp4
      
      cq = chargeofparticle_local(fermion_flav(1))
      cl = chargeofparticle_local(fermion_flav(3))

      
      if (ifirst.eq.0) then
          ifirst = 1
          megammin = 1.d-5
          cutoff=powheginput("#qpreccutoff")
          if(cutoff.le.0d0) cutoff=1d-6

          mlx=sqrt(mlep2)
          mlx2=mlep2


      endif

c     mauro 02/02/25
      ee =sqrt(el2_scheme)      ! must be real anyways
      if (ql.ne.0d0) then
         dczlm = gl(0)
         dczlp = gl(1)
      else
         dczlm = gn(0)
         dczlp = gn(1)
      endif
      cczlm=conjg(dczlm)
      cczlp=conjg(dczlp)
      
      if(dotp(p(:,3),p(:,5)).lt.megammin.or.
     +     dotp(p(:,4),p(:,5)).lt.megammin) then
         call setreal_ew16(p,fermion_flav,amp2)

         return
      endif
      if(dotp(p(:,1),p(:,5)).lt.cutoff.or.
     +     dotp(p(:,2),p(:,5)).lt.cutoff) then
         call setreal_ew16(p,fermion_flav,amp2)

         return
      endif

      
      if (cq.lt.0d0) then
          dczqm = gd(0)
          dczqp = gd(1)
      else
          dczqm = gu(0)
          dczqp = gu(1)
      endif

      cczqp=conjg(dczqp)
      cczqm=conjg(dczqm)


*
      if (fermion_flav(1).lt.0d0) then
          p4 = p(:,1)
          p3 = p(:,2)
      else
          p3 = p(:,1)
          p4 = p(:,2)
      endif
      p1 = p(:,3)
      p2 = p(:,4)
      k  = p(:,5)

      p1k=dotp(p1,k)
      p2k=dotp(p2,k)
      p3k=dotp(p3,k)
      p4k=dotp(p4,k)

      p1p4=dotp(p1,p4)
      p2p4=dotp(p2,p4)
      p3p4=dotp(p3,p4)
      kp4 =dotp(k ,p4)

      p1p3=dotp(p1,p3)
      p2p3=dotp(p2,p3)
      p4p3=dotp(p4,p3)
      kp3 =dotp(k ,p3)
      
      p1p2=dotp(p1,p2)
      p3p2=dotp(p3,p2)
      p4p2=dotp(p4,p2)
      kp2 =dotp(k ,p2)

      p2p1=dotp(p2,p1)
      p3p1=dotp(p3,p1)
      p4p1=dotp(p4,p1)
      kp1 =dotp(k ,p1)      


      vv=p1+p2+k
      ss=vv(0)**2-vv(1)**2-vv(2)**2-vv(3)**2
c      write(*,*)'ss',ss
      DDZFSR=1d0/(ss-ph_Zmass2 + ii*ph_ZmZw)
      CDZFSR=conjg(DDZFSR)
      DDAFSR=1d0/(ss)
      CDAFSR=DDAFSR

      vv=p1+p2
      ss=vv(0)**2-vv(1)**2-vv(2)**2-vv(3)**2
      
      DDZISR=1d0/(ss-ph_Zmass2 + ii*ph_ZmZw)
      CDZISR=conjg(DDZISR)
      DDAISR=1d0/(ss)
      CDAISR=DDAISR

      d1k=1d0/2d0/p1k
      d2k=1d0/2d0/p2k
      d3k=-1d0/2d0/p3k
      d4k=-1d0/2d0/p4k
      

      ep1p2p3k=e_(p1,p2,p3,k)


c ee**6*
      matel= 16*(8*CDAISR*cl**2*cq**4*DDAISR*(d3k**2*p3k*((p1p2 - p1p3)*p2k + 2*mlx2*(p1k + p2k) + p1k*(p1p2 + 2*p2k - p2p3) - mlx2*p3k) + 
     -          d4k**2*(p1k + p2k - p3k)*(p1p3*p2k + p1k*p2p3 + mlx2*p3k) + 
     -        d3k*d4k*(2*p1p2*p1p3**2 - 2*p1p2*p1p3*p2k + 2*p1p3**2*p2k - p1p3*p2k**2 - p1k**2*p2p3 + 4*p1p2*p1p3*p2p3 - 4*p1p3**2*p2p3 - 2*p1p2*p2k*p2p3 + 6*p1p3*p2k*p2p3 + 
     -           2*p1p2*p2p3**2 - 4*p1p3*p2p3**2 + 2*mlx2**2*p3k + 2*p1p2**2*p3k + p1p2*p2k*p3k - 4*p1p3*p2p3*p3k + 
     -           mlx2*(4*(p1p3 + p2p3)*(-p1k + p1p3 - p2k + p2p3) - (p1k - 4*p1p2 - 4*p1p3 + p2k - 4*p2p3)*p3k + 2*p3k**2) + 
     -           p1k*(-3*p1p3*p2k + 6*p1p3*p2p3 - 3*p2k*p2p3 + 2*p2p3**2 + p1p2*(-2*(p1p3 + p2p3) + p3k)))) + 
     -     8*CDAFSR*cl**4*cq**2*DDAFSR*(-(d1k**2*(2*mlx2**2*(p1p3 + p2p3 + p3k) - p1k*(p1k*p2p3 + p2k*p2p3 + (p1p2 + p2k - 2*p2p3)*p3k) + 
     -             mlx2*(p1p3*p2k - 2*p1p3*p2p3 + p2k*p2p3 + p1k*(p1p3 + 3*p2p3) + p2k*p3k - 2*p2p3*p3k + p1p2*(p1p3 + p2p3 + p3k)))) - 
     -        d2k**2*(2*mlx2**2*(p1p3 + p2p3 + p3k) - p2k*(p1p3*(p2k - 2*p3k) + p1p2*p3k + p1k*(p1p3 + p3k)) + 
     -           mlx2*(3*p1p3*p2k - 2*p1p3*p2p3 + p2k*p2p3 - 2*p1p3*p3k + p1k*(p1p3 + p2p3 + p3k) + p1p2*(p1p3 + p2p3 + p3k))) + 
     -        d1k*d2k*(2*p1p2**2*p1p3 + 2*p1p2*p1p3*p2k + 2*p1p3**2*p2k + p1p3*p2k**2 + p1k**2*p2p3 + 2*p1p2**2*p2p3 - 4*p1p2*p1p3*p2p3 + 2*p1p2*p2k*p2p3 - 2*p1p3*p2k*p2p3 + 
     -           p1p2*(2*p1p2 - 2*p1p3 + p2k - 2*p2p3)*p3k + mlx2*(2*p1k*p1p3 + 2*p2k*p2p3 + 4*p1p2*(p1p3 + p2p3) - (p1k - 4*p1p2 + p2k)*p3k + 2*p3k**2) + 
     -           p1k*(p2p3*(-p2k + 2*p2p3) - p1p3*(p2k + 2*p2p3) + p1p2*(2*(p1p3 + p2p3) + p3k)))) + 
     -     2*CDZISR*cq**2*DDZISR*(d3k**2*(cczlp*cczqp*dczqp*(2*dczlp*(mlx2 + p1k + p1p2 - p1p3)*p2k + dczlm*mlx2*(p1k + p2k - p3k)) + 
     -           cczlp*cczqm*dczqm*(2*dczlp*p1k*(mlx2 + p1p2 + p2k - p2p3) + dczlm*mlx2*(p1k + p2k - p3k)) + 
     -           cczlm*cczqm*dczqm*(2*dczlm*(mlx2 + p1k + p1p2 - p1p3)*p2k + dczlp*mlx2*(p1k + p2k - p3k)) + 
     -           cczlm*cczqp*dczqp*(2*dczlm*p1k*(mlx2 + p1p2 + p2k - p2p3) + dczlp*mlx2*(p1k + p2k - p3k)))*p3k + 
     -        d4k**2*(p1k + p2k - p3k)*(2*cczlm*dczlm*(cczqp*dczqp*p1p3*p2k + cczqm*dczqm*p1k*p2p3) + 2*cczlp*dczlp*(cczqm*dczqm*p1p3*p2k + cczqp*dczqp*p1k*p2p3) + 
     -           (cczlp*dczlm + cczlm*dczlp)*(cczqm*dczqm + cczqp*dczqp)*mlx2*p3k) - 
     -        2*d3k*d4k*(cczlm*cczqm*dczqm*(dczlp*mlx2*(p1k - p1p3 + p2k - p2p3 - p3k)*(p1p3 + p2p3 + p3k) + 
     -              dczlm*(mlx2*p1p3*p2k + p1k*p1p3*p2k + p1p2*p1p3*p2k - p1p3**2*p2k + mlx2*p1k*p2p3 + p1k**2*p2p3 + p1k*p1p2*p2p3 - 2*mlx2*p1p3*p2p3 - 3*p1k*p1p3*p2p3 - 
     -                 2*p1p2*p1p3*p2p3 + 2*p1p3**2*p2p3 + 2*mlx2*p2k*p2p3 + 2*p1k*p2k*p2p3 + 2*p1p2*p2k*p2p3 - 3*p1p3*p2k*p2p3 - 2*mlx2*p2p3**2 - p1k*p2p3**2 - 2*p1p2*p2p3**2 + 
     -                 2*p1p3*p2p3**2 - ((mlx2 + p1p2)*(mlx2 + p1k + p1p2 - p1p3) + (mlx2 + p1p2 - 2*p1p3)*p2p3)*p3k)) + 
     -           cczlp*cczqp*dczqp*(dczlm*mlx2*(p1k - p1p3 + p2k - p2p3 - p3k)*(p1p3 + p2p3 + p3k) + 
     -              dczlp*(mlx2*p1p3*p2k + p1k*p1p3*p2k + p1p2*p1p3*p2k - p1p3**2*p2k + mlx2*p1k*p2p3 + p1k**2*p2p3 + p1k*p1p2*p2p3 - 2*mlx2*p1p3*p2p3 - 3*p1k*p1p3*p2p3 - 
     -                 2*p1p2*p1p3*p2p3 + 2*p1p3**2*p2p3 + 2*mlx2*p2k*p2p3 + 2*p1k*p2k*p2p3 + 2*p1p2*p2k*p2p3 - 3*p1p3*p2k*p2p3 - 2*mlx2*p2p3**2 - p1k*p2p3**2 - 2*p1p2*p2p3**2 + 
     -                 2*p1p3*p2p3**2 - ((mlx2 + p1p2)*(mlx2 + p1k + p1p2 - p1p3) + (mlx2 + p1p2 - 2*p1p3)*p2p3)*p3k)) + 
     -           cczlm*cczqp*dczqp*(dczlp*mlx2*(p1k - p1p3 + p2k - p2p3 - p3k)*(p1p3 + p2p3 + p3k) + 
     -              dczlm*(2*p1k*p1p3*(p1p2 + p2k) + p1p2*p1p3*(-2*p1p3 + p2k - 2*p2p3) + p1k*(p1p2 - 3*p1p3 + p2k)*p2p3 - p1k*p2p3**2 - p1p3*(p2k - 2*p2p3)*(p1p3 - p2k + p2p3) - 
     -                 mlx2**2*p3k - p1p2*(p1p2 + p1p3 + p2k)*p3k + (p1p2 + 2*p1p3)*p2p3*p3k + 
     -                 mlx2*(p1p3*(-2*p1p3 + p2k - 2*p2p3) + p1k*(2*p1p3 + p2p3) - (2*p1p2 + p1p3 + p2k - p2p3)*p3k))) + 
     -           cczlp*cczqm*dczqm*(dczlm*mlx2*(p1k - p1p3 + p2k - p2p3 - p3k)*(p1p3 + p2p3 + p3k) + 
     -              dczlp*(2*p1k*p1p3*(p1p2 + p2k) + p1p2*p1p3*(-2*p1p3 + p2k - 2*p2p3) + p1k*(p1p2 - 3*p1p3 + p2k)*p2p3 - p1k*p2p3**2 - p1p3*(p2k - 2*p2p3)*(p1p3 - p2k + p2p3) - 
     -                 mlx2**2*p3k - p1p2*(p1p2 + p1p3 + p2k)*p3k + (p1p2 + 2*p1p3)*p2p3*p3k + 
     -                 mlx2*(p1p3*(-2*p1p3 + p2k - 2*p2p3) + p1k*(2*p1p3 + p2p3) - (2*p1p2 + p1p3 + p2k - p2p3)*p3k))))) + 
     -     2*CDZFSR*cl**2*DDZFSR*(-(d1k**2*(cczlp*cczqp*dczqp*(2*dczlp*p2p3*(mlx2**2 - p1k*(p1k + p2k - p3k) + mlx2*(2*p1k + p1p2 - p1p3 + p2k - p3k)) + 
     -                dczlm*mlx2*(mlx2 + p1k)*(p1p3 + p2p3 + p3k)) + cczlm*cczqm*dczqm*
     -              (2*dczlm*p2p3*(mlx2**2 - p1k*(p1k + p2k - p3k) + mlx2*(2*p1k + p1p2 - p1p3 + p2k - p3k)) + dczlp*mlx2*(mlx2 + p1k)*(p1p3 + p2p3 + p3k)) + 
     -             cczlm*cczqp*dczqp*(dczlp*mlx2*(mlx2 + p1k)*(p1p3 + p2p3 + p3k) + 2*dczlm*(mlx2 + p1p2 + p2k - p2p3)*(-(p1k*p3k) + mlx2*(p1p3 + p3k))) + 
     -             cczlp*cczqm*dczqm*(dczlm*mlx2*(mlx2 + p1k)*(p1p3 + p2p3 + p3k) + 2*dczlp*(mlx2 + p1p2 + p2k - p2p3)*(-(p1k*p3k) + mlx2*(p1p3 + p3k))))) - 
     -        d2k**2*(cczlp*cczqm*dczqm*(2*dczlp*p1p3*(mlx2**2 - p2k*(p1k + p2k - p3k) + mlx2*(p1k + p1p2 + 2*p2k - p2p3 - p3k)) + dczlm*mlx2*(mlx2 + p2k)*(p1p3 + p2p3 + p3k)) + 
     -           cczlm*cczqp*dczqp*(2*dczlm*p1p3*(mlx2**2 - p2k*(p1k + p2k - p3k) + mlx2*(p1k + p1p2 + 2*p2k - p2p3 - p3k)) + dczlp*mlx2*(mlx2 + p2k)*(p1p3 + p2p3 + p3k)) + 
     -           cczlm*cczqm*dczqm*(dczlp*mlx2*(mlx2 + p2k)*(p1p3 + p2p3 + p3k) + 2*dczlm*(mlx2 + p1k + p1p2 - p1p3)*(-(p2k*p3k) + mlx2*(p2p3 + p3k))) + 
     -           cczlp*cczqp*dczqp*(dczlm*mlx2*(mlx2 + p2k)*(p1p3 + p2p3 + p3k) + 2*dczlp*(mlx2 + p1k + p1p2 - p1p3)*(-(p2k*p3k) + mlx2*(p2p3 + p3k)))) + 
     -        d1k*d2k*(cczlm*cczqm*dczqm*(dczlp*mlx2*((p1k + 2*p1p2 + p2k)*(p1p3 + p2p3) - (p1k - 2*p1p2 + p2k)*p3k + 2*p3k**2) + 
     -              2*dczlm*(-(p1p2*p1p3*p2k) + p1p3**2*p2k + p1k**2*p2p3 + 2*p1p2**2*p2p3 - 2*p1p2*p1p3*p2p3 + 2*p1p2*p2k*p2p3 - p1p3*p2k*p2p3 + p1p2*(p1p2 - p1p3 - p2p3)*p3k + 
     -                 mlx2*(-(p1p3*p2k) + 2*p1p2*p2p3 + p2k*p2p3 + p1p2*p3k) + p1k*(3*p1p2*p2p3 + p2p3**2 - p1p3*(p2k + p2p3) + p1p2*p3k))) + 
     -           cczlp*cczqp*dczqp*(dczlm*mlx2*((p1k + 2*p1p2 + p2k)*(p1p3 + p2p3) - (p1k - 2*p1p2 + p2k)*p3k + 2*p3k**2) + 
     -              2*dczlp*(-(p1p2*p1p3*p2k) + p1p3**2*p2k + p1k**2*p2p3 + 2*p1p2**2*p2p3 - 2*p1p2*p1p3*p2p3 + 2*p1p2*p2k*p2p3 - p1p3*p2k*p2p3 + p1p2*(p1p2 - p1p3 - p2p3)*p3k + 
     -                 mlx2*(-(p1p3*p2k) + 2*p1p2*p2p3 + p2k*p2p3 + p1p2*p3k) + p1k*(3*p1p2*p2p3 + p2p3**2 - p1p3*(p2k + p2p3) + p1p2*p3k))) + 
     -           cczlm*cczqp*dczqp*(dczlp*mlx2*((p1k + 2*p1p2 + p2k)*(p1p3 + p2p3) - (p1k - 2*p1p2 + p2k)*p3k + 2*p3k**2) + 
     -              2*dczlm*(p1p3*(2*p1p2**2 + 3*p1p2*p2k + p1p3*p2k + p2k**2 - (2*p1p2 + p2k)*p2p3) + p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + 
     -                 p1p2*(p1p2 - p1p3 + p2k - p2p3)*p3k + mlx2*(p1k*(p1p3 - p2p3) + p1p2*(2*p1p3 + p3k)))) + 
     -           cczlp*cczqm*dczqm*(dczlm*mlx2*((p1k + 2*p1p2 + p2k)*(p1p3 + p2p3) - (p1k - 2*p1p2 + p2k)*p3k + 2*p3k**2) + 
     -              2*dczlp*(p1p3*(2*p1p2**2 + 3*p1p2*p2k + p1p3*p2k + p2k**2 - (2*p1p2 + p2k)*p2p3) + p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + 
     -                 p1p2*(p1p2 - p1p3 + p2k - p2p3)*p3k + mlx2*(p1k*(p1p3 - p2p3) + p1p2*(2*p1p3 + p3k)))))) + 
     -     CDAISR*cl*cq**2*(cl*d2k*d3k*DDZFSR*ep1p2p3k*(dczlp*(3*dczqm*mlx2 - dczqp*mlx2 + 2*dczqm*(p1p2 + p1p3 + p2k - p2p3)) + 
     -           dczlm*(dczqm*mlx2 - 3*dczqp*mlx2 - 2*dczqp*(p1p2 + p1p3 + p2k - p2p3))) - 
     -        cl*d1k*d4k*DDZFSR*ep1p2p3k*(dczlp*(3*dczqm*mlx2 - dczqp*mlx2 + 2*dczqm*(p1p2 + p1p3 + p2k - p2p3)) + 
     -           dczlm*(dczqm*mlx2 - 3*dczqp*mlx2 - 2*dczqp*(p1p2 + p1p3 + p2k - p2p3))) + 
     -        cl*d1k*d3k*DDZFSR*ep1p2p3k*(dczlm*(3*dczqm*mlx2 - dczqp*mlx2 + 2*dczqm*(p1k + p1p2 - p1p3 + p2p3)) + 
     -           dczlp*(dczqm*mlx2 - 3*dczqp*mlx2 - 2*dczqp*(p1k + p1p2 - p1p3 + p2p3))) - 
     -        cl*d2k*d4k*DDZFSR*ep1p2p3k*(dczlm*(3*dczqm*mlx2 - dczqp*mlx2 + 2*dczqm*(p1k + p1p2 - p1p3 + p2p3)) + 
     -           dczlp*(dczqm*mlx2 - 3*dczqp*mlx2 - 2*dczqp*(p1k + p1p2 - p1p3 + p2p3))) + 
     -        2*cq*d3k**2*DDZISR*(dczlm*(2*dczqm*(p1k + p1p2 - p1p3)*p2k + 2*dczqp*p1k*(p1p2 + p2k - p2p3) + dczqp*mlx2*(3*p1k + p2k - p3k) + dczqm*mlx2*(p1k + 3*p2k - p3k)) + 
     -           dczlp*(2*dczqp*(p1k + p1p2 - p1p3)*p2k + 2*dczqm*p1k*(p1p2 + p2k - p2p3) + dczqm*mlx2*(3*p1k + p2k - p3k) + dczqp*mlx2*(p1k + 3*p2k - p3k)))*p3k + 
     -        2*cq*d4k**2*DDZISR*(p1k + p2k - p3k)*(2*(dczlp*dczqm*p1p3*p2k + dczlm*dczqp*p1p3*p2k + dczlm*dczqm*p1k*p2p3 + dczlp*dczqp*p1k*p2p3) + 
     -           (dczlm + dczlp)*(dczqm + dczqp)*mlx2*p3k) + 4*cl**2*cq*d2k*d3k*DDAFSR*
     -         (-(p1p3**2*p2k) - p1p3*p2k**2 + p1k*p1p3*p2p3 - 3*p1k*p2k*p2p3 + 5*p1p3*p2k*p2p3 + 3*p1k*p2p3**2 - 4*p1p3*p2p3**2 + 2*mlx2**2*p3k + p1p2**2*p3k + 
     -           2*(p1p3*(p2k - 2*p2p3) + p1k*(-p2k + p2p3))*p3k + p1p2*(-(p1k*p2p3) - (p2k - p2p3)*(2*p2p3 + p3k) + p1p3*(-p2k + 2*p2p3 + p3k)) + 
     -           mlx2*(-2*(p1k + 2*p2k - 2*p2p3)*p2p3 + (3*p1p2 - 3*p2k + 5*p2p3)*p3k + 2*p3k**2 + p1p3*(-2*p2k + 4*p2p3 + p3k))) + 
     -        4*cl**2*cq*d1k*d4k*DDAFSR*(2*p1p2**2*p1p3 - 2*p1p2*p1p3**2 + 3*p1p2*p1p3*p2k - p1p3**2*p2k + p1p3*p2k**2 + 2*p1p2**2*p2p3 - 6*p1p2*p1p3*p2p3 + 4*p1p3**2*p2p3 + 
     -           2*p1p2*p2k*p2p3 - 3*p1p3*p2k*p2p3 + p1k*(2*p1p2*p1p3 - (-3*p1p2 + 5*p1p3 + p2k)*p2p3 + p2p3**2) + 
     -           (p1p2**2 + p1p2*(-3*p1p3 + p2k - 3*p2p3) - 2*p1p3*(p2k - 2*p2p3))*p3k + 2*mlx2**2*(2*(p1p3 + p2p3) + p3k) + 
     -           mlx2*(-4*p1p3**2 + 4*p1p3*p2k - 8*p1p3*p2p3 + 4*p2k*p2p3 + p1k*(4*p1p3 + 6*p2p3) - 5*p1p3*p3k + p2k*p3k - 5*p2p3*p3k + 3*p1p2*(2*(p1p3 + p2p3) + p3k))) - 
     -        4*cl**2*cq*d2k*d4k*DDAFSR*(2*p1p2**2*p1p3 + 3*p1p2*p1p3*p2k + p1p3**2*p2k + p1k**2*p2p3 + 2*p1p2**2*p2p3 - 6*p1p2*p1p3*p2p3 + 2*p1p2*p2k*p2p3 - 5*p1p3*p2k*p2p3 - 
     -           2*p1p2*p2p3**2 + 4*p1p3*p2p3**2 + p1p2**2*p3k - 3*p1p2*p1p3*p3k - 3*p1p2*p2p3*p3k + 4*p1p3*p2p3*p3k + 2*mlx2**2*(2*(p1p3 + p2p3) + p3k) + 
     -           mlx2*(6*p1p3*p2k - 8*p1p3*p2p3 + 4*p2k*p2p3 - 4*p2p3**2 - 5*p1p3*p3k - 5*p2p3*p3k + 3*p1p2*(2*(p1p3 + p2p3) + p3k) + p1k*(4*(p1p3 + p2p3) + p3k)) - 
     -           p1k*(p1p3*(p2k + 3*p2p3) - p1p2*(2*p1p3 + 3*p2p3 + p3k) + p2p3*(p2p3 + 2*p3k))) - 
     -        4*cl**2*cq*d1k*d3k*DDAFSR*(-(p1k**2*p2p3) + p1p3*(2*p1p2*p1p3 - p1p2*p2k + 3*p1p3*p2k + (2*p1p2 - 4*p1p3 + p2k)*p2p3) + 2*mlx2**2*p3k + 
     -           (p1p2**2 + 2*p1p3*(p2k - 2*p2p3) + p1p2*(p1p3 + p2p3))*p3k - p1k*(3*p1p3*p2k - 5*p1p3*p2p3 + p2p3**2 + 2*p2k*p3k - 2*p2p3*p3k + p1p2*(2*p1p3 + p2p3 + p3k)) + 
     -           mlx2*(4*p1p3**2 + p3k*(3*p1p2 + p2p3 + 2*p3k) - p1k*(4*p1p3 + 2*p2p3 + 3*p3k) + p1p3*(-2*p2k + 4*p2p3 + 5*p3k))) + 
     -        cl*d1k*d4k*DDZFSR*(dczlp*dczqm*(mlx2**2*(6*p1p3 + 2*p2p3 + 3*p3k) + 
     -              mlx2*(4*p1k*p1p3 + 10*p1p2*p1p3 - 6*p1p3**2 + 5*p1p3*p2k - p1k*p2p3 + 2*p1p2*p2p3 - 6*p1p3*p2p3 + (5*p1p2 - 6*p1p3 + 2*p2k - 2*p2p3)*p3k) + 
     -              2*(p1p3*(2*p1p2 + p2k)*(p1p2 - p1p3 + p2k) + p1p3*(-2*p1p2 + 2*p1p3 - p2k)*p2p3 + p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + 
     -                 (p1p2**2 + p1p2*(-3*p1p3 + p2k - p2p3) + 2*p1p3*(-p2k + p2p3))*p3k)) + 
     -           dczlm*dczqp*(mlx2**2*(6*p1p3 + 2*p2p3 + 3*p3k) + mlx2*(4*p1k*p1p3 + 10*p1p2*p1p3 - 6*p1p3**2 + 5*p1p3*p2k - p1k*p2p3 + 2*p1p2*p2p3 - 6*p1p3*p2p3 + 
     -                 (5*p1p2 - 6*p1p3 + 2*p2k - 2*p2p3)*p3k) + 2*(p1p3*(2*p1p2 + p2k)*(p1p2 - p1p3 + p2k) + p1p3*(-2*p1p2 + 2*p1p3 - p2k)*p2p3 + 
     -                 p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + (p1p2**2 + p1p2*(-3*p1p3 + p2k - p2p3) + 2*p1p3*(-p2k + p2p3))*p3k)) + 
     -           dczlm*dczqm*(4*(p1p2 - p1p3)*p2p3*(2*p1k + p1p2 - p1p3 + p2k - p3k) + mlx2**2*(2*p1p3 + 6*p2p3 + p3k) + 
     -              mlx2*(4*p1k*p1p3 + 2*p1p2*p1p3 - 2*p1p3**2 + 3*p1p3*p2k + 13*p1k*p2p3 + 10*p1p2*p2p3 - 10*p1p3*p2p3 + 8*p2k*p2p3 + (p1p2 - 4*(p1p3 + 2*p2p3))*p3k)) + 
     -           dczlp*dczqp*(4*(p1p2 - p1p3)*p2p3*(2*p1k + p1p2 - p1p3 + p2k - p3k) + mlx2**2*(2*p1p3 + 6*p2p3 + p3k) + 
     -              mlx2*(4*p1k*p1p3 + 2*p1p2*p1p3 - 2*p1p3**2 + 3*p1p3*p2k + 13*p1k*p2p3 + 10*p1p2*p2p3 - 10*p1p3*p2p3 + 8*p2k*p2p3 + (p1p2 - 4*(p1p3 + 2*p2p3))*p3k))) + 
     -        4*cq*d3k*d4k*DDZISR*(dczlm*dczqm*(mlx2*p1p3*(-p1k + p1p3) + p1p3*(-2*mlx2 - p1k - p1p2 + p1p3)*p2k - 
     -              ((p1k - 2*p1p3)*(2*mlx2 + p1k + p1p2 - p1p3) + (3*mlx2 + 2*(p1k + p1p2) - 3*p1p3)*p2k)*p2p3 + (3*mlx2 + p1k + 2*p1p2 - 2*p1p3)*p2p3**2 + 
     -              (mlx2**2 + p1p2*(p1k + p1p2 - p1p3) + (p1p2 - 2*p1p3)*p2p3 + mlx2*(2*p1p2 + p1p3 - p2k + 3*p2p3))*p3k + mlx2*p3k**2) + 
     -           dczlp*dczqp*(mlx2*p1p3*(-p1k + p1p3) + p1p3*(-2*mlx2 - p1k - p1p2 + p1p3)*p2k - 
     -              ((p1k - 2*p1p3)*(2*mlx2 + p1k + p1p2 - p1p3) + (3*mlx2 + 2*(p1k + p1p2) - 3*p1p3)*p2k)*p2p3 + (3*mlx2 + p1k + 2*p1p2 - 2*p1p3)*p2p3**2 + 
     -              (mlx2**2 + p1p2*(p1k + p1p2 - p1p3) + (p1p2 - 2*p1p3)*p2p3 + mlx2*(2*p1p2 + p1p3 - p2k + 3*p2p3))*p3k + mlx2*p3k**2) + 
     -           dczlp*dczqm*(p1k*(-2*p1p3*(p1p2 + p2k) - (p1p2 - 3*p1p3 + p2k)*p2p3 + p2p3**2) + p1p3*((p2k - 2*p2p3)*(p1p3 - p2k + p2p3) + p1p2*(2*p1p3 - p2k + 2*p2p3)) + 
     -              mlx2**2*p3k + p1p2*(p1p2 + p1p3 + p2k)*p3k - (p1p2 + 2*p1p3)*p2p3*p3k + 
     -              mlx2*(3*p1p3**2 - 2*p1p3*p2k + 4*p1p3*p2p3 - p2k*p2p3 + p2p3**2 + (2*p1p2 + 3*p1p3 + p2p3)*p3k + p3k**2 - p1k*(3*p1p3 + 2*p2p3 + p3k))) + 
     -           dczlm*dczqp*(p1k*(-2*p1p3*(p1p2 + p2k) - (p1p2 - 3*p1p3 + p2k)*p2p3 + p2p3**2) + p1p3*((p2k - 2*p2p3)*(p1p3 - p2k + p2p3) + p1p2*(2*p1p3 - p2k + 2*p2p3)) + 
     -              mlx2**2*p3k + p1p2*(p1p2 + p1p3 + p2k)*p3k - (p1p2 + 2*p1p3)*p2p3*p3k + 
     -              mlx2*(3*p1p3**2 - 2*p1p3*p2k + 4*p1p3*p2p3 - p2k*p2p3 + p2p3**2 + (2*p1p2 + 3*p1p3 + p2p3)*p3k + p3k**2 - p1k*(3*p1p3 + 2*p2p3 + p3k)))) + 
     -        cl*d2k*d3k*DDZFSR*(dczlm*dczqm*(3*mlx2**2*p3k - 4*(p1k + p1p2 - p1p3)*(p2k - p2p3)*(p2p3 + p3k) + 
     -              mlx2*(-(p1p3*(p2k - 2*p2p3)) - p1k*p2p3 + 6*p2p3**2 + 3*p1p2*p3k + 8*p2p3*p3k + 4*p3k**2 - 6*p2k*(p2p3 + p3k))) + 
     -           dczlp*dczqp*(3*mlx2**2*p3k - 4*(p1k + p1p2 - p1p3)*(p2k - p2p3)*(p2p3 + p3k) + 
     -              mlx2*(-(p1p3*(p2k - 2*p2p3)) - p1k*p2p3 + 6*p2p3**2 + 3*p1p2*p3k + 8*p2p3*p3k + 4*p3k**2 - 6*p2k*(p2p3 + p3k))) + 
     -           dczlp*dczqm*(mlx2**2*p3k + 2*(-(p1p3*p2k*(p1p2 + p1p3 + p2k)) - p1k*(p1p2 - p1p3 + p2k)*p2p3 + p1p3*(2*p1p2 + 3*p2k)*p2p3 + (p1k - 2*p1p3)*p2p3**2 + 
     -                 p1p2*(p1p2 + p1p3 + p2k)*p3k - (p1p2 + 2*p1p3)*p2p3*p3k) + mlx2*(-3*p1k*p2p3 + 3*p1p2*p3k + 2*p2p3*(-p2k + p2p3 + p3k) + p1p3*(-3*p2k + 6*p2p3 + 2*p3k))) + 
     -           dczlm*dczqp*(mlx2**2*p3k + 2*(-(p1p3*p2k*(p1p2 + p1p3 + p2k)) - p1k*(p1p2 - p1p3 + p2k)*p2p3 + p1p3*(2*p1p2 + 3*p2k)*p2p3 + (p1k - 2*p1p3)*p2p3**2 + 
     -                 p1p2*(p1p2 + p1p3 + p2k)*p3k - (p1p2 + 2*p1p3)*p2p3*p3k) + mlx2*(-3*p1k*p2p3 + 3*p1p2*p3k + 2*p2p3*(-p2k + p2p3 + p3k) + p1p3*(-3*p2k + 6*p2p3 + 2*p3k)))) - 
     -        cl*d1k*d3k*DDZFSR*(dczlm*dczqm*(-2*(p1k + p1p2 - p1p3)*p1p3*p2k - 2*(p1k - 2*p1p3)*(p1k + p1p2 - p1p3)*p2p3 + 2*p1p3*p2k*p2p3 - 2*p1k*p2p3**2 + mlx2**2*p3k + 
     -              2*(p1p2*(p1k + p1p2 - p1p3) + (p1p2 - 2*p1p3)*p2p3)*p3k + mlx2*(-(p1k*(2*p1p3 + 3*p2p3)) + p1p3*(2*p1p3 - 3*p2k + 6*p2p3) + 3*p1p2*p3k + 2*(p1p3 + p2p3)*p3k)) + 
     -           dczlp*dczqp*(-2*(p1k + p1p2 - p1p3)*p1p3*p2k - 2*(p1k - 2*p1p3)*(p1k + p1p2 - p1p3)*p2p3 + 2*p1p3*p2k*p2p3 - 2*p1k*p2p3**2 + mlx2**2*p3k + 
     -              2*(p1p2*(p1k + p1p2 - p1p3) + (p1p2 - 2*p1p3)*p2p3)*p3k + mlx2*(-(p1k*(2*p1p3 + 3*p2p3)) + p1p3*(2*p1p3 - 3*p2k + 6*p2p3) + 3*p1p2*p3k + 2*(p1p3 + p2p3)*p3k)) + 
     -           dczlp*dczqm*(3*mlx2**2*p3k - 4*(p1k - p1p3)*(p1p2 + p2k - p2p3)*(p1p3 + p3k) + 
     -              mlx2*(p1p3*(6*p1p3 - p2k + 2*p2p3) + 3*p1p2*p3k + 8*p1p3*p3k + 4*p3k**2 - p1k*(6*p1p3 + p2p3 + 6*p3k))) + 
     -           dczlm*dczqp*(3*mlx2**2*p3k - 4*(p1k - p1p3)*(p1p2 + p2k - p2p3)*(p1p3 + p3k) + 
     -              mlx2*(p1p3*(6*p1p3 - p2k + 2*p2p3) + 3*p1p2*p3k + 8*p1p3*p3k + 4*p3k**2 - p1k*(6*p1p3 + p2p3 + 6*p3k)))) - 
     -        cl*d2k*d4k*DDZFSR*(dczlp*dczqm*(4*p1p3*(p1p2 - p2p3)*(p1k + p1p2 + 2*p2k - p2p3 - p3k) + mlx2**2*(6*p1p3 + 2*p2p3 + p3k) + 
     -              mlx2*(8*p1k*p1p3 + 10*p1p2*p1p3 + 13*p1p3*p2k + 3*p1k*p2p3 + 2*p1p2*p2p3 - 10*p1p3*p2p3 + 4*p2k*p2p3 - 2*p2p3**2 + (p1p2 - 4*(2*p1p3 + p2p3))*p3k)) + 
     -           dczlm*dczqp*(4*p1p3*(p1p2 - p2p3)*(p1k + p1p2 + 2*p2k - p2p3 - p3k) + mlx2**2*(6*p1p3 + 2*p2p3 + p3k) + 
     -              mlx2*(8*p1k*p1p3 + 10*p1p2*p1p3 + 13*p1p3*p2k + 3*p1k*p2p3 + 2*p1p2*p2p3 - 10*p1p3*p2p3 + 4*p2k*p2p3 - 2*p2p3**2 + (p1p2 - 4*(2*p1p3 + p2p3))*p3k)) + 
     -           dczlm*dczqm*(mlx2**2*(2*p1p3 + 6*p2p3 + 3*p3k) + mlx2*(2*p1p2*p1p3 + 4*p2k*p2p3 - 6*p2p3*(p2p3 + p3k) + 5*p1p2*(2*p2p3 + p3k) + p1k*(5*p2p3 + 2*p3k) - 
     -                 p1p3*(p2k + 6*p2p3 + 2*p3k)) + 2*(p1k**2*p2p3 + p1p2**2*(2*p2p3 + p3k) + p1p3*(p1p3*p2k - p2k*p2p3 + 2*p2p3*(p2p3 + p3k)) - 
     -                 p1k*(p1p3*(p2k + p2p3) - p1p2*(3*p2p3 + p3k) + p2p3*(p2p3 + 2*p3k)) - p1p2*(p1p3*(p2k + 2*p2p3 + p3k) + p2p3*(-2*p2k + 2*p2p3 + 3*p3k)))) + 
     -           dczlp*dczqp*(mlx2**2*(2*p1p3 + 6*p2p3 + 3*p3k) + mlx2*(2*p1p2*p1p3 + 4*p2k*p2p3 - 6*p2p3*(p2p3 + p3k) + 5*p1p2*(2*p2p3 + p3k) + p1k*(5*p2p3 + 2*p3k) - 
     -                 p1p3*(p2k + 6*p2p3 + 2*p3k)) + 2*(p1k**2*p2p3 + p1p2**2*(2*p2p3 + p3k) + p1p3*(p1p3*p2k - p2k*p2p3 + 2*p2p3*(p2p3 + p3k)) - 
     -                 p1k*(p1p3*(p2k + p2p3) - p1p2*(3*p2p3 + p3k) + p2p3*(p2p3 + 2*p3k)) - p1p2*(p1p3*(p2k + 2*p2p3 + p3k) + p2p3*(-2*p2k + 2*p2p3 + 3*p3k)))))) + 
     -     CDAFSR*cl**2*cq*(-(cq*d2k*d3k*DDZISR*ep1p2p3k*(dczlp*(3*dczqm*mlx2 - dczqp*mlx2 + 2*dczqm*(p1p2 + p1p3 + p2k - p2p3)) + 
     -             dczlm*(dczqm*mlx2 - 3*dczqp*mlx2 - 2*dczqp*(p1p2 + p1p3 + p2k - p2p3)))) + 
     -        cq*d1k*d4k*DDZISR*ep1p2p3k*(dczlp*(3*dczqm*mlx2 - dczqp*mlx2 + 2*dczqm*(p1p2 + p1p3 + p2k - p2p3)) + 
     -           dczlm*(dczqm*mlx2 - 3*dczqp*mlx2 - 2*dczqp*(p1p2 + p1p3 + p2k - p2p3))) - 
     -        cq*d1k*d3k*DDZISR*ep1p2p3k*(dczlm*(3*dczqm*mlx2 - dczqp*mlx2 + 2*dczqm*(p1k + p1p2 - p1p3 + p2p3)) + 
     -           dczlp*(dczqm*mlx2 - 3*dczqp*mlx2 - 2*dczqp*(p1k + p1p2 - p1p3 + p2p3))) + 
     -        cq*d2k*d4k*DDZISR*ep1p2p3k*(dczlm*(3*dczqm*mlx2 - dczqp*mlx2 + 2*dczqm*(p1k + p1p2 - p1p3 + p2p3)) + 
     -           dczlp*(dczqm*mlx2 - 3*dczqp*mlx2 - 2*dczqp*(p1k + p1p2 - p1p3 + p2p3))) + 
     -        4*cl*cq**2*d2k*d3k*DDAISR*(-(p1p3**2*p2k) - p1p3*p2k**2 + p1k*p1p3*p2p3 - 3*p1k*p2k*p2p3 + 5*p1p3*p2k*p2p3 + 3*p1k*p2p3**2 - 4*p1p3*p2p3**2 + 2*mlx2**2*p3k + 
     -           p1p2**2*p3k + 2*(p1p3*(p2k - 2*p2p3) + p1k*(-p2k + p2p3))*p3k + p1p2*(-(p1k*p2p3) - (p2k - p2p3)*(2*p2p3 + p3k) + p1p3*(-p2k + 2*p2p3 + p3k)) + 
     -           mlx2*(-2*(p1k + 2*p2k - 2*p2p3)*p2p3 + (3*p1p2 - 3*p2k + 5*p2p3)*p3k + 2*p3k**2 + p1p3*(-2*p2k + 4*p2p3 + p3k))) + 
     -        4*cl*cq**2*d1k*d4k*DDAISR*(2*p1p2**2*p1p3 - 2*p1p2*p1p3**2 + 3*p1p2*p1p3*p2k - p1p3**2*p2k + p1p3*p2k**2 + 2*p1p2**2*p2p3 - 6*p1p2*p1p3*p2p3 + 4*p1p3**2*p2p3 + 
     -           2*p1p2*p2k*p2p3 - 3*p1p3*p2k*p2p3 + p1k*(2*p1p2*p1p3 - (-3*p1p2 + 5*p1p3 + p2k)*p2p3 + p2p3**2) + 
     -           (p1p2**2 + p1p2*(-3*p1p3 + p2k - 3*p2p3) - 2*p1p3*(p2k - 2*p2p3))*p3k + 2*mlx2**2*(2*(p1p3 + p2p3) + p3k) + 
     -           mlx2*(-4*p1p3**2 + 4*p1p3*p2k - 8*p1p3*p2p3 + 4*p2k*p2p3 + p1k*(4*p1p3 + 6*p2p3) - 5*p1p3*p3k + p2k*p3k - 5*p2p3*p3k + 3*p1p2*(2*(p1p3 + p2p3) + p3k))) - 
     -        4*cl*cq**2*d2k*d4k*DDAISR*(2*p1p2**2*p1p3 + 3*p1p2*p1p3*p2k + p1p3**2*p2k + p1k**2*p2p3 + 2*p1p2**2*p2p3 - 6*p1p2*p1p3*p2p3 + 2*p1p2*p2k*p2p3 - 5*p1p3*p2k*p2p3 - 
     -           2*p1p2*p2p3**2 + 4*p1p3*p2p3**2 + p1p2**2*p3k - 3*p1p2*p1p3*p3k - 3*p1p2*p2p3*p3k + 4*p1p3*p2p3*p3k + 2*mlx2**2*(2*(p1p3 + p2p3) + p3k) + 
     -           mlx2*(6*p1p3*p2k - 8*p1p3*p2p3 + 4*p2k*p2p3 - 4*p2p3**2 - 5*p1p3*p3k - 5*p2p3*p3k + 3*p1p2*(2*(p1p3 + p2p3) + p3k) + p1k*(4*(p1p3 + p2p3) + p3k)) - 
     -           p1k*(p1p3*(p2k + 3*p2p3) - p1p2*(2*p1p3 + 3*p2p3 + p3k) + p2p3*(p2p3 + 2*p3k))) - 
     -        2*cl*d1k**2*DDZFSR*(dczlm*dczqm*(-2*p1k*p2p3*(p1k + p2k - p3k) + 2*mlx2*p2p3*(p1p2 - p1p3 + p2k - p3k) + mlx2**2*(p1p3 + 3*p2p3 + p3k) + 
     -              mlx2*p1k*(p1p3 + 5*p2p3 + p3k)) + dczlp*dczqp*(-2*p1k*p2p3*(p1k + p2k - p3k) + 2*mlx2*p2p3*(p1p2 - p1p3 + p2k - p3k) + mlx2**2*(p1p3 + 3*p2p3 + p3k) + 
     -              mlx2*p1k*(p1p3 + 5*p2p3 + p3k)) + dczlp*dczqm*(mlx2*p1k*(p1p3 + p2p3 - p3k) - 2*p1k*(p1p2 + p2k - p2p3)*p3k + 2*mlx2*(p1p2 + p2k - p2p3)*(p1p3 + p3k) + 
     -              mlx2**2*(3*p1p3 + p2p3 + 3*p3k)) + dczlm*dczqp*(mlx2*p1k*(p1p3 + p2p3 - p3k) - 2*p1k*(p1p2 + p2k - p2p3)*p3k + 2*mlx2*(p1p2 + p2k - p2p3)*(p1p3 + p3k) + 
     -              mlx2**2*(3*p1p3 + p2p3 + 3*p3k))) - 4*cl*cq**2*d1k*d3k*DDAISR*
     -         (-(p1k**2*p2p3) + p1p3*(2*p1p2*p1p3 - p1p2*p2k + 3*p1p3*p2k + (2*p1p2 - 4*p1p3 + p2k)*p2p3) + 2*mlx2**2*p3k + 
     -           (p1p2**2 + 2*p1p3*(p2k - 2*p2p3) + p1p2*(p1p3 + p2p3))*p3k - p1k*(3*p1p3*p2k - 5*p1p3*p2p3 + p2p3**2 + 2*p2k*p3k - 2*p2p3*p3k + p1p2*(2*p1p3 + p2p3 + p3k)) + 
     -           mlx2*(4*p1p3**2 + p3k*(3*p1p2 + p2p3 + 2*p3k) - p1k*(4*p1p3 + 2*p2p3 + 3*p3k) + p1p3*(-2*p2k + 4*p2p3 + 5*p3k))) + 
     -        cq*d1k*d4k*DDZISR*(dczlp*dczqm*(mlx2**2*(6*p1p3 + 2*p2p3 + 3*p3k) + 
     -              mlx2*(10*p1p2*p1p3 - 6*p1p3**2 + 7*p1p3*p2k + 2*p1p2*p2p3 - 6*p1p3*p2p3 + 2*p2k*p2p3 + p1k*(6*p1p3 + p2p3) + (5*p1p2 - 8*p1p3 + 2*p2k - 4*p2p3)*p3k) + 
     -              2*(p1p3*(2*p1p2 + p2k)*(p1p2 - p1p3 + p2k) + p1p3*(-2*p1p2 + 2*p1p3 - p2k)*p2p3 + p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + 
     -                 (p1p2**2 + p1p2*(-3*p1p3 + p2k - p2p3) + 2*p1p3*(-p2k + p2p3))*p3k)) + 
     -           dczlm*dczqp*(mlx2**2*(6*p1p3 + 2*p2p3 + 3*p3k) + mlx2*(10*p1p2*p1p3 - 6*p1p3**2 + 7*p1p3*p2k + 2*p1p2*p2p3 - 6*p1p3*p2p3 + 2*p2k*p2p3 + p1k*(6*p1p3 + p2p3) + 
     -                 (5*p1p2 - 8*p1p3 + 2*p2k - 4*p2p3)*p3k) + 2*(p1p3*(2*p1p2 + p2k)*(p1p2 - p1p3 + p2k) + p1p3*(-2*p1p2 + 2*p1p3 - p2k)*p2p3 + 
     -                 p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + (p1p2**2 + p1p2*(-3*p1p3 + p2k - p2p3) + 2*p1p3*(-p2k + p2p3))*p3k)) + 
     -           dczlm*dczqm*(4*(p1p2 - p1p3)*p2p3*(2*p1k + p1p2 - p1p3 + p2k - p3k) + mlx2**2*(2*p1p3 + 6*p2p3 + p3k) + 
     -              mlx2*(2*p1k*p1p3 + 2*p1p2*p1p3 - 2*p1p3**2 + p1p3*p2k + 11*p1k*p2p3 + 10*p1p2*p2p3 - 10*p1p3*p2p3 + 6*p2k*p2p3 + (p1p2 - 2*(p1p3 + 3*p2p3))*p3k)) + 
     -           dczlp*dczqp*(4*(p1p2 - p1p3)*p2p3*(2*p1k + p1p2 - p1p3 + p2k - p3k) + mlx2**2*(2*p1p3 + 6*p2p3 + p3k) + 
     -              mlx2*(2*p1k*p1p3 + 2*p1p2*p1p3 - 2*p1p3**2 + p1p3*p2k + 11*p1k*p2p3 + 10*p1p2*p2p3 - 10*p1p3*p2p3 + 6*p2k*p2p3 + (p1p2 - 2*(p1p3 + 3*p2p3))*p3k))) + 
     -        cq*d2k*d3k*DDZISR*(dczlm*dczqm*(3*mlx2**2*p3k - 4*(p1k + p1p2 - p1p3)*(p2k - p2p3)*(p2p3 + p3k) - 
     -              mlx2*((p1k + 6*p2k - 6*p2p3)*p2p3 - (2*p1k + 3*p1p2 - 4*p2k + 6*p2p3)*p3k + p1p3*(p2k - 2*p2p3 + 2*p3k))) + 
     -           dczlp*dczqp*(3*mlx2**2*p3k - 4*(p1k + p1p2 - p1p3)*(p2k - p2p3)*(p2p3 + p3k) - 
     -              mlx2*((p1k + 6*p2k - 6*p2p3)*p2p3 - (2*p1k + 3*p1p2 - 4*p2k + 6*p2p3)*p3k + p1p3*(p2k - 2*p2p3 + 2*p3k))) + 
     -           dczlp*dczqm*(mlx2**2*p3k + 2*(-(p1p3*p2k*(p1p2 + p1p3 + p2k)) - p1k*(p1p2 - p1p3 + p2k)*p2p3 + p1p3*(2*p1p2 + 3*p2k)*p2p3 + (p1k - 2*p1p3)*p2p3**2 + 
     -                 p1p2*(p1p2 + p1p3 + p2k)*p3k - (p1p2 + 2*p1p3)*p2p3*p3k) + 
     -              mlx2*(-3*p1k*p2p3 + 2*p2p3**2 - 2*p1k*p3k + 3*p1p2*p3k + 4*p2p3*p3k + 4*p3k**2 - 2*p2k*(p2p3 + p3k) + p1p3*(-3*p2k + 6*p2p3 + 4*p3k))) + 
     -           dczlm*dczqp*(mlx2**2*p3k + 2*(-(p1p3*p2k*(p1p2 + p1p3 + p2k)) - p1k*(p1p2 - p1p3 + p2k)*p2p3 + p1p3*(2*p1p2 + 3*p2k)*p2p3 + (p1k - 2*p1p3)*p2p3**2 + 
     -                 p1p2*(p1p2 + p1p3 + p2k)*p3k - (p1p2 + 2*p1p3)*p2p3*p3k) + 
     -              mlx2*(-3*p1k*p2p3 + 2*p2p3**2 - 2*p1k*p3k + 3*p1p2*p3k + 4*p2p3*p3k + 4*p3k**2 - 2*p2k*(p2p3 + p3k) + p1p3*(-3*p2k + 6*p2p3 + 4*p3k)))) - 
     -        2*cl*d2k**2*DDZFSR*(dczlp*dczqm*(-2*p1p3*p2k*(p1k + p2k - p3k) + mlx2**2*(3*p1p3 + p2p3 + p3k) + 
     -              mlx2*(2*p1k*p1p3 + 2*p1p2*p1p3 + 5*p1p3*p2k - 2*p1p3*p2p3 + p2k*p2p3 - 2*p1p3*p3k + p2k*p3k)) + 
     -           dczlm*dczqp*(-2*p1p3*p2k*(p1k + p2k - p3k) + mlx2**2*(3*p1p3 + p2p3 + p3k) + 
     -              mlx2*(2*p1k*p1p3 + 2*p1p2*p1p3 + 5*p1p3*p2k - 2*p1p3*p2p3 + p2k*p2p3 - 2*p1p3*p3k + p2k*p3k)) + 
     -           dczlm*dczqm*(-2*(p1k + p1p2 - p1p3)*p2k*p3k + mlx2**2*(p1p3 + 3*(p2p3 + p3k)) + 
     -              mlx2*(p2k*(p2p3 - p3k) + 2*(p1k + p1p2)*(p2p3 + p3k) + p1p3*(p2k - 2*(p2p3 + p3k)))) + 
     -           dczlp*dczqp*(-2*(p1k + p1p2 - p1p3)*p2k*p3k + mlx2**2*(p1p3 + 3*(p2p3 + p3k)) + mlx2*(p2k*(p2p3 - p3k) + 2*(p1k + p1p2)*(p2p3 + p3k) + p1p3*(p2k - 2*(p2p3 + p3k)))))
     -          - cq*d1k*d3k*DDZISR*(dczlp*dczqm*(3*mlx2**2*p3k - 4*(p1k - p1p3)*(p1p2 + p2k - p2p3)*(p1p3 + p3k) - 
     -              mlx2*(6*p1k*p1p3 - 6*p1p3**2 + p1p3*p2k + p1k*p2p3 - 2*p1p3*p2p3 + (4*p1k - 3*p1p2 - 6*p1p3 - 2*p2k + 2*p2p3)*p3k)) + 
     -           dczlm*dczqp*(3*mlx2**2*p3k - 4*(p1k - p1p3)*(p1p2 + p2k - p2p3)*(p1p3 + p3k) - 
     -              mlx2*(6*p1k*p1p3 - 6*p1p3**2 + p1p3*p2k + p1k*p2p3 - 2*p1p3*p2p3 + (4*p1k - 3*p1p2 - 6*p1p3 - 2*p2k + 2*p2p3)*p3k)) + 
     -           dczlm*dczqm*(-2*(p1k + p1p2 - p1p3)*p1p3*p2k - 2*(p1k - 2*p1p3)*(p1k + p1p2 - p1p3)*p2p3 + 2*p1p3*p2k*p2p3 - 2*p1k*p2p3**2 + mlx2**2*p3k + 
     -              2*(p1p2*(p1k + p1p2 - p1p3) + (p1p2 - 2*p1p3)*p2p3)*p3k + 
     -              mlx2*(2*p1p3**2 - p1k*(2*p1p3 + 3*p2p3 + 2*p3k) + p1p3*(-3*p2k + 6*p2p3 + 4*p3k) + p3k*(3*p1p2 - 2*p2k + 4*(p2p3 + p3k)))) + 
     -           dczlp*dczqp*(-2*(p1k + p1p2 - p1p3)*p1p3*p2k - 2*(p1k - 2*p1p3)*(p1k + p1p2 - p1p3)*p2p3 + 2*p1p3*p2k*p2p3 - 2*p1k*p2p3**2 + mlx2**2*p3k + 
     -              2*(p1p2*(p1k + p1p2 - p1p3) + (p1p2 - 2*p1p3)*p2p3)*p3k + 
     -              mlx2*(2*p1p3**2 - p1k*(2*p1p3 + 3*p2p3 + 2*p3k) + p1p3*(-3*p2k + 6*p2p3 + 4*p3k) + p3k*(3*p1p2 - 2*p2k + 4*(p2p3 + p3k))))) + 
     -        2*cl*d1k*d2k*DDZFSR*(dczlm*(2*dczqp*(p1p3*(2*p1p2**2 + p1p2*(3*p2k - 2*p2p3) + p2k*(p1p3 + p2k - p2p3)) + p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + 
     -                 p1p2*(p1p2 - p1p3 + p2k - p2p3)*p3k) + dczqp*mlx2*
     -               (3*p1k*p1p3 + 6*p1p2*p1p3 + p1p3*p2k - p1k*p2p3 + 2*p1p2*p2p3 + p2k*p2p3 - (p1k - 4*p1p2 + p2k)*p3k + 2*p3k**2) + 
     -              dczqm*mlx2*(-(p1p3*p2k) + 3*p2k*p2p3 + p1k*(p1p3 + p2p3 - p3k) - p2k*p3k + 2*p3k**2 + 2*p1p2*(p1p3 + 3*p2p3 + 2*p3k)) + 
     -              2*dczqm*(p1p3*p2k*(p1p3 - p2p3) + p1k**2*p2p3 + p1p2**2*(2*p2p3 + p3k) + p1k*(3*p1p2*p2p3 + p2p3**2 - p1p3*(p2k + p2p3) + p1p2*p3k) - 
     -                 p1p2*(p2p3*(-2*p2k + p3k) + p1p3*(p2k + 2*p2p3 + p3k)))) + 
     -           dczlp*(2*dczqm*(p1p3*(2*p1p2**2 + p1p2*(3*p2k - 2*p2p3) + p2k*(p1p3 + p2k - p2p3)) + p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + 
     -                 p1p2*(p1p2 - p1p3 + p2k - p2p3)*p3k) + dczqm*mlx2*
     -               (3*p1k*p1p3 + 6*p1p2*p1p3 + p1p3*p2k - p1k*p2p3 + 2*p1p2*p2p3 + p2k*p2p3 - (p1k - 4*p1p2 + p2k)*p3k + 2*p3k**2) + 
     -              dczqp*mlx2*(-(p1p3*p2k) + 3*p2k*p2p3 + p1k*(p1p3 + p2p3 - p3k) - p2k*p3k + 2*p3k**2 + 2*p1p2*(p1p3 + 3*p2p3 + 2*p3k)) + 
     -              2*dczqp*(p1p3*p2k*(p1p3 - p2p3) + p1k**2*p2p3 + p1p2**2*(2*p2p3 + p3k) + p1k*(3*p1p2*p2p3 + p2p3**2 - p1p3*(p2k + p2p3) + p1p2*p3k) - 
     -                 p1p2*(p2p3*(-2*p2k + p3k) + p1p3*(p2k + 2*p2p3 + p3k))))) - 
     -        cq*d2k*d4k*DDZISR*(dczlp*dczqm*(4*p1p3*(p1p2 - p2p3)*(p1k + p1p2 + 2*p2k - p2p3 - p3k) + mlx2**2*(6*p1p3 + 2*p2p3 + p3k) + 
     -              mlx2*(11*p1p3*p2k - 10*p1p3*p2p3 + 2*p2k*p2p3 - 2*p2p3**2 + p1k*(6*p1p3 + p2p3) - 2*(3*p1p3 + p2p3)*p3k + p1p2*(10*p1p3 + 2*p2p3 + p3k))) + 
     -           dczlm*dczqp*(4*p1p3*(p1p2 - p2p3)*(p1k + p1p2 + 2*p2k - p2p3 - p3k) + mlx2**2*(6*p1p3 + 2*p2p3 + p3k) + 
     -              mlx2*(11*p1p3*p2k - 10*p1p3*p2p3 + 2*p2k*p2p3 - 2*p2p3**2 + p1k*(6*p1p3 + p2p3) - 2*(3*p1p3 + p2p3)*p3k + p1p2*(10*p1p3 + 2*p2p3 + p3k))) + 
     -           dczlm*dczqm*(mlx2**2*(2*p1p3 + 6*p2p3 + 3*p3k) + mlx2*(2*p1p2*p1p3 + p1p3*p2k - 6*p1p3*p2p3 + 6*p2k*p2p3 - 6*p2p3**2 - 4*(p1p3 + 2*p2p3)*p3k + 
     -                 5*p1p2*(2*p2p3 + p3k) + p1k*(2*p1p3 + 7*p2p3 + 2*p3k)) + 
     -              2*(p1k**2*p2p3 + p1p2**2*(2*p2p3 + p3k) + p1p3*(p1p3*p2k - p2k*p2p3 + 2*p2p3*(p2p3 + p3k)) - 
     -                 p1k*(p1p3*(p2k + p2p3) - p1p2*(3*p2p3 + p3k) + p2p3*(p2p3 + 2*p3k)) - p1p2*(p1p3*(p2k + 2*p2p3 + p3k) + p2p3*(-2*p2k + 2*p2p3 + 3*p3k)))) + 
     -           dczlp*dczqp*(mlx2**2*(2*p1p3 + 6*p2p3 + 3*p3k) + mlx2*(2*p1p2*p1p3 + p1p3*p2k - 6*p1p3*p2p3 + 6*p2k*p2p3 - 6*p2p3**2 - 4*(p1p3 + 2*p2p3)*p3k + 
     -                 5*p1p2*(2*p2p3 + p3k) + p1k*(2*p1p3 + 7*p2p3 + 2*p3k)) + 
     -              2*(p1k**2*p2p3 + p1p2**2*(2*p2p3 + p3k) + p1p3*(p1p3*p2k - p2k*p2p3 + 2*p2p3*(p2p3 + p3k)) - 
     -                 p1k*(p1p3*(p2k + p2p3) - p1p2*(3*p2p3 + p3k) + p2p3*(p2p3 + 2*p3k)) - p1p2*(p1p3*(p2k + 2*p2p3 + p3k) + p2p3*(-2*p2k + 2*p2p3 + 3*p3k)))))) + 
     -     CDZISR*cl*cq*(cl*cq*d2k*d3k*DDAFSR*ep1p2p3k*(cczlp*(3*cczqm*mlx2 - cczqp*mlx2 + 2*cczqm*(p1p2 + p1p3 + p2k - p2p3)) + 
     -           cczlm*(cczqm*mlx2 - 3*cczqp*mlx2 - 2*cczqp*(p1p2 + p1p3 + p2k - p2p3))) - 
     -        cl*cq*d1k*d4k*DDAFSR*ep1p2p3k*(cczlp*(3*cczqm*mlx2 - cczqp*mlx2 + 2*cczqm*(p1p2 + p1p3 + p2k - p2p3)) + 
     -           cczlm*(cczqm*mlx2 - 3*cczqp*mlx2 - 2*cczqp*(p1p2 + p1p3 + p2k - p2p3))) + 
     -        d2k*d3k*DDZFSR*ep1p2p3k*(cczlm*cczqm*dczlp*dczqm*mlx2 - cczlp*cczqp*dczlm*dczqp*mlx2 - cczlm*cczqp*dczqp*(dczlp*mlx2 + 2*dczlm*(mlx2 + p1p2 + p1p3 + p2k - p2p3)) + 
     -           cczlp*cczqm*dczqm*(dczlm*mlx2 + 2*dczlp*(mlx2 + p1p2 + p1p3 + p2k - p2p3))) - 
     -        d1k*d4k*DDZFSR*ep1p2p3k*(cczlm*cczqm*dczlp*dczqm*mlx2 - cczlp*cczqp*dczlm*dczqp*mlx2 - cczlm*cczqp*dczqp*(dczlp*mlx2 + 2*dczlm*(mlx2 + p1p2 + p1p3 + p2k - p2p3)) + 
     -           cczlp*cczqm*dczqm*(dczlm*mlx2 + 2*dczlp*(mlx2 + p1p2 + p1p3 + p2k - p2p3))) + 
     -        cl*cq*d1k*d3k*DDAFSR*ep1p2p3k*(cczlm*(3*cczqm*mlx2 - cczqp*mlx2 + 2*cczqm*(p1k + p1p2 - p1p3 + p2p3)) + 
     -           cczlp*(cczqm*mlx2 - 3*cczqp*mlx2 - 2*cczqp*(p1k + p1p2 - p1p3 + p2p3))) - 
     -        cl*cq*d2k*d4k*DDAFSR*ep1p2p3k*(cczlm*(3*cczqm*mlx2 - cczqp*mlx2 + 2*cczqm*(p1k + p1p2 - p1p3 + p2p3)) + 
     -           cczlp*(cczqm*mlx2 - 3*cczqp*mlx2 - 2*cczqp*(p1k + p1p2 - p1p3 + p2p3))) + 
     -        d1k*d3k*DDZFSR*ep1p2p3k*(cczlp*cczqm*dczlm*dczqm*mlx2 - cczlm*cczqp*dczlp*dczqp*mlx2 + cczlm*cczqm*dczqm*(dczlp*mlx2 + 2*dczlm*(mlx2 + p1k + p1p2 - p1p3 + p2p3)) - 
     -           cczlp*cczqp*dczqp*(dczlm*mlx2 + 2*dczlp*(mlx2 + p1k + p1p2 - p1p3 + p2p3))) - 
     -        d2k*d4k*DDZFSR*ep1p2p3k*(cczlp*cczqm*dczlm*dczqm*mlx2 - cczlm*cczqp*dczlp*dczqp*mlx2 + cczlm*cczqm*dczqm*(dczlp*mlx2 + 2*dczlm*(mlx2 + p1k + p1p2 - p1p3 + p2p3)) - 
     -           cczlp*cczqp*dczqp*(dczlm*mlx2 + 2*dczlp*(mlx2 + p1k + p1p2 - p1p3 + p2p3))) + 
     -        2*cq**2*d3k**2*DDAISR*(cczlm*(2*cczqm*(p1k + p1p2 - p1p3)*p2k + 2*cczqp*p1k*(p1p2 + p2k - p2p3) + cczqp*mlx2*(3*p1k + p2k - p3k) + cczqm*mlx2*(p1k + 3*p2k - p3k)) + 
     -           cczlp*(2*cczqp*(p1k + p1p2 - p1p3)*p2k + 2*cczqm*p1k*(p1p2 + p2k - p2p3) + cczqm*mlx2*(3*p1k + p2k - p3k) + cczqp*mlx2*(p1k + 3*p2k - p3k)))*p3k + 
     -        2*cq**2*d4k**2*DDAISR*(p1k + p2k - p3k)*(2*(cczlp*cczqm*p1p3*p2k + cczlm*cczqp*p1p3*p2k + cczlm*cczqm*p1k*p2p3 + cczlp*cczqp*p1k*p2p3) + 
     -           (cczlm + cczlp)*(cczqm + cczqp)*mlx2*p3k) + cl*cq*d1k*d4k*DDAFSR*
     -         (cczlp*cczqm*(mlx2**2*(6*p1p3 + 2*p2p3 + 3*p3k) + mlx2*(10*p1p2*p1p3 - 6*p1p3**2 + 7*p1p3*p2k + 2*p1p2*p2p3 - 6*p1p3*p2p3 + 2*p2k*p2p3 + p1k*(6*p1p3 + p2p3) + 
     -                 (5*p1p2 - 8*p1p3 + 2*p2k - 4*p2p3)*p3k) + 2*(p1p3*(2*p1p2 + p2k)*(p1p2 - p1p3 + p2k) + p1p3*(-2*p1p2 + 2*p1p3 - p2k)*p2p3 + 
     -                 p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + (p1p2**2 + p1p2*(-3*p1p3 + p2k - p2p3) + 2*p1p3*(-p2k + p2p3))*p3k)) + 
     -           cczlm*cczqp*(mlx2**2*(6*p1p3 + 2*p2p3 + 3*p3k) + mlx2*(10*p1p2*p1p3 - 6*p1p3**2 + 7*p1p3*p2k + 2*p1p2*p2p3 - 6*p1p3*p2p3 + 2*p2k*p2p3 + p1k*(6*p1p3 + p2p3) + 
     -                 (5*p1p2 - 8*p1p3 + 2*p2k - 4*p2p3)*p3k) + 2*(p1p3*(2*p1p2 + p2k)*(p1p2 - p1p3 + p2k) + p1p3*(-2*p1p2 + 2*p1p3 - p2k)*p2p3 + 
     -                 p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + (p1p2**2 + p1p2*(-3*p1p3 + p2k - p2p3) + 2*p1p3*(-p2k + p2p3))*p3k)) + 
     -           cczlm*cczqm*(4*(p1p2 - p1p3)*p2p3*(2*p1k + p1p2 - p1p3 + p2k - p3k) + mlx2**2*(2*p1p3 + 6*p2p3 + p3k) + 
     -              mlx2*(2*p1k*p1p3 + 2*p1p2*p1p3 - 2*p1p3**2 + p1p3*p2k + 11*p1k*p2p3 + 10*p1p2*p2p3 - 10*p1p3*p2p3 + 6*p2k*p2p3 + (p1p2 - 2*(p1p3 + 3*p2p3))*p3k)) + 
     -           cczlp*cczqp*(4*(p1p2 - p1p3)*p2p3*(2*p1k + p1p2 - p1p3 + p2k - p3k) + mlx2**2*(2*p1p3 + 6*p2p3 + p3k) + 
     -              mlx2*(2*p1k*p1p3 + 2*p1p2*p1p3 - 2*p1p3**2 + p1p3*p2k + 11*p1k*p2p3 + 10*p1p2*p2p3 - 10*p1p3*p2p3 + 6*p2k*p2p3 + (p1p2 - 2*(p1p3 + 3*p2p3))*p3k))) + 
     -        4*cq**2*d3k*d4k*DDAISR*(cczlm*cczqm*(mlx2*p1p3*(-p1k + p1p3) + p1p3*(-2*mlx2 - p1k - p1p2 + p1p3)*p2k - 
     -              ((p1k - 2*p1p3)*(2*mlx2 + p1k + p1p2 - p1p3) + (3*mlx2 + 2*(p1k + p1p2) - 3*p1p3)*p2k)*p2p3 + (3*mlx2 + p1k + 2*p1p2 - 2*p1p3)*p2p3**2 + 
     -              (mlx2**2 + p1p2*(p1k + p1p2 - p1p3) + (p1p2 - 2*p1p3)*p2p3 + mlx2*(2*p1p2 + p1p3 - p2k + 3*p2p3))*p3k + mlx2*p3k**2) + 
     -           cczlp*cczqp*(mlx2*p1p3*(-p1k + p1p3) + p1p3*(-2*mlx2 - p1k - p1p2 + p1p3)*p2k - 
     -              ((p1k - 2*p1p3)*(2*mlx2 + p1k + p1p2 - p1p3) + (3*mlx2 + 2*(p1k + p1p2) - 3*p1p3)*p2k)*p2p3 + (3*mlx2 + p1k + 2*p1p2 - 2*p1p3)*p2p3**2 + 
     -              (mlx2**2 + p1p2*(p1k + p1p2 - p1p3) + (p1p2 - 2*p1p3)*p2p3 + mlx2*(2*p1p2 + p1p3 - p2k + 3*p2p3))*p3k + mlx2*p3k**2) + 
     -           cczlp*cczqm*(p1k*(-2*p1p3*(p1p2 + p2k) - (p1p2 - 3*p1p3 + p2k)*p2p3 + p2p3**2) + p1p3*((p2k - 2*p2p3)*(p1p3 - p2k + p2p3) + p1p2*(2*p1p3 - p2k + 2*p2p3)) + 
     -              mlx2**2*p3k + p1p2*(p1p2 + p1p3 + p2k)*p3k - (p1p2 + 2*p1p3)*p2p3*p3k + 
     -              mlx2*(3*p1p3**2 - 2*p1p3*p2k + 4*p1p3*p2p3 - p2k*p2p3 + p2p3**2 + (2*p1p2 + 3*p1p3 + p2p3)*p3k + p3k**2 - p1k*(3*p1p3 + 2*p2p3 + p3k))) + 
     -           cczlm*cczqp*(p1k*(-2*p1p3*(p1p2 + p2k) - (p1p2 - 3*p1p3 + p2k)*p2p3 + p2p3**2) + p1p3*((p2k - 2*p2p3)*(p1p3 - p2k + p2p3) + p1p2*(2*p1p3 - p2k + 2*p2p3)) + 
     -              mlx2**2*p3k + p1p2*(p1p2 + p1p3 + p2k)*p3k - (p1p2 + 2*p1p3)*p2p3*p3k + 
     -              mlx2*(3*p1p3**2 - 2*p1p3*p2k + 4*p1p3*p2p3 - p2k*p2p3 + p2p3**2 + (2*p1p2 + 3*p1p3 + p2p3)*p3k + p3k**2 - p1k*(3*p1p3 + 2*p2p3 + p3k)))) + 
     -        d2k*d3k*DDZFSR*(cczlp*cczqp*dczqp*(2*dczlp*(mlx2 + p1k + p1p2 - p1p3)*(mlx2*p3k - 2*(p2k - p2p3)*(p2p3 + p3k)) + 
     -              dczlm*mlx2*(-(p1p3*(p2k - 2*p2p3)) - p1k*p2p3 + (mlx2 + p1p2)*p3k + 2*p2p3*(-p2k + p2p3 + p3k))) + 
     -           cczlm*cczqm*dczqm*(2*dczlm*(mlx2 + p1k + p1p2 - p1p3)*(mlx2*p3k - 2*(p2k - p2p3)*(p2p3 + p3k)) + 
     -              dczlp*mlx2*(-(p1p3*(p2k - 2*p2p3)) - p1k*p2p3 + (mlx2 + p1p2)*p3k + 2*p2p3*(-p2k + p2p3 + p3k))) + 
     -           cczlp*cczqm*dczqm*(2*dczlp*(-(p1p3*p2k*(mlx2 + p1p2 + p1p3 + p2k)) + (-(mlx2*(p1k - 2*p1p3)) - p1k*(p1p2 - p1p3 + p2k) + p1p3*(2*p1p2 + 3*p2k))*p2p3 + 
     -                 (p1k - 2*p1p3)*p2p3**2 + (mlx2*(p1p2 + p1p3) + p1p2*(p1p2 + p1p3 + p2k) - (p1p2 + 2*p1p3)*p2p3)*p3k) + 
     -              dczlm*mlx2*(-(p1p3*p2k) + 2*p2p3**2 + (mlx2 + p1p2)*p3k + 4*p2p3*p3k + 4*p3k**2 + 2*p1p3*(p2p3 + p3k) - 2*p2k*(p2p3 + p3k) - p1k*(p2p3 + 2*p3k))) + 
     -           cczlm*cczqp*dczqp*(2*dczlm*(-(p1p3*p2k*(mlx2 + p1p2 + p1p3 + p2k)) + (-(mlx2*(p1k - 2*p1p3)) - p1k*(p1p2 - p1p3 + p2k) + p1p3*(2*p1p2 + 3*p2k))*p2p3 + 
     -                 (p1k - 2*p1p3)*p2p3**2 + (mlx2*(p1p2 + p1p3) + p1p2*(p1p2 + p1p3 + p2k) - (p1p2 + 2*p1p3)*p2p3)*p3k) + 
     -              dczlp*mlx2*(-(p1p3*p2k) + 2*p2p3**2 + (mlx2 + p1p2)*p3k + 4*p2p3*p3k + 4*p3k**2 + 2*p1p3*(p2p3 + p3k) - 2*p2k*(p2p3 + p3k) - p1k*(p2p3 + 2*p3k)))) + 
     -        cl*cq*d2k*d3k*DDAFSR*(cczlm*cczqm*(3*mlx2**2*p3k - 4*(p1k + p1p2 - p1p3)*(p2k - p2p3)*(p2p3 + p3k) - 
     -              mlx2*((p1k + 6*p2k - 6*p2p3)*p2p3 - (2*p1k + 3*p1p2 - 4*p2k + 6*p2p3)*p3k + p1p3*(p2k - 2*p2p3 + 2*p3k))) + 
     -           cczlp*cczqp*(3*mlx2**2*p3k - 4*(p1k + p1p2 - p1p3)*(p2k - p2p3)*(p2p3 + p3k) - 
     -              mlx2*((p1k + 6*p2k - 6*p2p3)*p2p3 - (2*p1k + 3*p1p2 - 4*p2k + 6*p2p3)*p3k + p1p3*(p2k - 2*p2p3 + 2*p3k))) + 
     -           cczlp*cczqm*(mlx2**2*p3k + 2*(-(p1p3*p2k*(p1p2 + p1p3 + p2k)) - p1k*(p1p2 - p1p3 + p2k)*p2p3 + p1p3*(2*p1p2 + 3*p2k)*p2p3 + (p1k - 2*p1p3)*p2p3**2 + 
     -                 p1p2*(p1p2 + p1p3 + p2k)*p3k - (p1p2 + 2*p1p3)*p2p3*p3k) + 
     -              mlx2*(-3*p1k*p2p3 + 2*p2p3**2 - 2*p1k*p3k + 3*p1p2*p3k + 4*p2p3*p3k + 4*p3k**2 - 2*p2k*(p2p3 + p3k) + p1p3*(-3*p2k + 6*p2p3 + 4*p3k))) + 
     -           cczlm*cczqp*(mlx2**2*p3k + 2*(-(p1p3*p2k*(p1p2 + p1p3 + p2k)) - p1k*(p1p2 - p1p3 + p2k)*p2p3 + p1p3*(2*p1p2 + 3*p2k)*p2p3 + (p1k - 2*p1p3)*p2p3**2 + 
     -                 p1p2*(p1p2 + p1p3 + p2k)*p3k - (p1p2 + 2*p1p3)*p2p3*p3k) + 
     -              mlx2*(-3*p1k*p2p3 + 2*p2p3**2 - 2*p1k*p3k + 3*p1p2*p3k + 4*p2p3*p3k + 4*p3k**2 - 2*p2k*(p2p3 + p3k) + p1p3*(-3*p2k + 6*p2p3 + 4*p3k)))) + 
     -        d1k*d4k*DDZFSR*(cczlp*cczqp*dczqp*(2*dczlp*p2p3*(2*mlx2**2 + mlx2*(5*p1k + 4*p1p2 - 4*p1p3 + 3*p2k - 3*p3k) + 2*(p1p2 - p1p3)*(2*p1k + p1p2 - p1p3 + p2k - p3k)) + 
     -              dczlm*mlx2*(2*p1k*p1p3 + 2*p1p2*p1p3 - 2*p1p3**2 + p1p3*p2k + p1k*p2p3 + 2*p1p2*p2p3 - 2*p1p3*p2p3 + p1p2*p3k - 2*p1p3*p3k + mlx2*(2*(p1p3 + p2p3) + p3k))) + 
     -           cczlm*cczqm*dczqm*(2*dczlm*p2p3*(2*mlx2**2 + mlx2*(5*p1k + 4*p1p2 - 4*p1p3 + 3*p2k - 3*p3k) + 2*(p1p2 - p1p3)*(2*p1k + p1p2 - p1p3 + p2k - p3k)) + 
     -              dczlp*mlx2*(2*p1k*p1p3 + 2*p1p2*p1p3 - 2*p1p3**2 + p1p3*p2k + p1k*p2p3 + 2*p1p2*p2p3 - 2*p1p3*p2p3 + p1p2*p3k - 2*p1p3*p3k + mlx2*(2*(p1p3 + p2p3) + p3k))) + 
     -           cczlm*cczqp*dczqp*(dczlp*mlx2*(4*p1k*p1p3 + 2*p1p2*p1p3 - 2*p1p3**2 + 3*p1p3*p2k + 3*p1k*p2p3 + 2*p1p2*p2p3 - 2*p1p3*p2p3 + 2*p2k*p2p3 + 
     -                 (p1p2 - 2*(2*p1p3 + p2p3))*p3k + mlx2*(2*(p1p3 + p2p3) + p3k)) + 
     -              2*dczlm*(p1p3*(2*p1p2 + p2k)*(p1p2 - p1p3 + p2k) + p1p3*(-2*p1p2 + 2*p1p3 - p2k)*p2p3 + p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + 
     -                 (p1p2**2 + p1p2*(-3*p1p3 + p2k - p2p3) + 2*p1p3*(-p2k + p2p3))*p3k + mlx2**2*(2*p1p3 + p3k) + 
     -                 mlx2*(p1k*(p1p3 - p2p3) - 2*p1p3*(-2*p1p2 + p1p3 - p2k + p2p3) + (2*p1p2 - 2*p1p3 + p2k - p2p3)*p3k))) + 
     -           cczlp*cczqm*dczqm*(dczlm*mlx2*(4*p1k*p1p3 + 2*p1p2*p1p3 - 2*p1p3**2 + 3*p1p3*p2k + 3*p1k*p2p3 + 2*p1p2*p2p3 - 2*p1p3*p2p3 + 2*p2k*p2p3 + 
     -                 (p1p2 - 2*(2*p1p3 + p2p3))*p3k + mlx2*(2*(p1p3 + p2p3) + p3k)) + 
     -              2*dczlp*(p1p3*(2*p1p2 + p2k)*(p1p2 - p1p3 + p2k) + p1p3*(-2*p1p2 + 2*p1p3 - p2k)*p2p3 + p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + 
     -                 (p1p2**2 + p1p2*(-3*p1p3 + p2k - p2p3) + 2*p1p3*(-p2k + p2p3))*p3k + mlx2**2*(2*p1p3 + p3k) + 
     -                 mlx2*(p1k*(p1p3 - p2p3) - 2*p1p3*(-2*p1p2 + p1p3 - p2k + p2p3) + (2*p1p2 - 2*p1p3 + p2k - p2p3)*p3k)))) - 
     -        d1k*d3k*DDZFSR*(cczlp*cczqp*dczqp*(2*dczlp*(-((mlx2 + p1k + p1p2 - p1p3)*p1p3*p2k) - (p1k - 2*p1p3)*(mlx2 + p1k + p1p2 - p1p3)*p2p3 + p1p3*p2k*p2p3 - p1k*p2p3**2 + 
     -                 p1p2*(mlx2 + p1k + p1p2 - p1p3)*p3k + (mlx2 + p1p2 - 2*p1p3)*p2p3*p3k) + 
     -              dczlm*mlx2*(p1p3*(2*p1p3 - p2k + 2*p2p3) + (mlx2 + p1p2 + 4*p1p3 - 2*p2k + 2*p2p3)*p3k + 4*p3k**2 - p1k*(2*p1p3 + p2p3 + 2*p3k))) + 
     -           cczlm*cczqm*dczqm*(2*dczlm*(-((mlx2 + p1k + p1p2 - p1p3)*p1p3*p2k) - (p1k - 2*p1p3)*(mlx2 + p1k + p1p2 - p1p3)*p2p3 + p1p3*p2k*p2p3 - p1k*p2p3**2 + 
     -                 p1p2*(mlx2 + p1k + p1p2 - p1p3)*p3k + (mlx2 + p1p2 - 2*p1p3)*p2p3*p3k) + 
     -              dczlp*mlx2*(p1p3*(2*p1p3 - p2k + 2*p2p3) + (mlx2 + p1p2 + 4*p1p3 - 2*p2k + 2*p2p3)*p3k + 4*p3k**2 - p1k*(2*p1p3 + p2p3 + 2*p3k))) + 
     -           cczlp*cczqm*dczqm*(2*dczlp*(mlx2 + p1p2 + p2k - p2p3)*(mlx2*p3k - 2*(p1k - p1p3)*(p1p3 + p3k)) + 
     -              dczlm*mlx2*(-(p1k*(2*p1p3 + p2p3)) + (mlx2 + p1p2)*p3k + p1p3*(2*p1p3 - p2k + 2*(p2p3 + p3k)))) + 
     -           cczlm*cczqp*dczqp*(2*dczlm*(mlx2 + p1p2 + p2k - p2p3)*(mlx2*p3k - 2*(p1k - p1p3)*(p1p3 + p3k)) + 
     -              dczlp*mlx2*(-(p1k*(2*p1p3 + p2p3)) + (mlx2 + p1p2)*p3k + p1p3*(2*p1p3 - p2k + 2*(p2p3 + p3k))))) - 
     -        cl*cq*d1k*d3k*DDAFSR*(cczlp*cczqm*(3*mlx2**2*p3k - 4*(p1k - p1p3)*(p1p2 + p2k - p2p3)*(p1p3 + p3k) - 
     -              mlx2*(6*p1k*p1p3 - 6*p1p3**2 + p1p3*p2k + p1k*p2p3 - 2*p1p3*p2p3 + (4*p1k - 3*p1p2 - 6*p1p3 - 2*p2k + 2*p2p3)*p3k)) + 
     -           cczlm*cczqp*(3*mlx2**2*p3k - 4*(p1k - p1p3)*(p1p2 + p2k - p2p3)*(p1p3 + p3k) - 
     -              mlx2*(6*p1k*p1p3 - 6*p1p3**2 + p1p3*p2k + p1k*p2p3 - 2*p1p3*p2p3 + (4*p1k - 3*p1p2 - 6*p1p3 - 2*p2k + 2*p2p3)*p3k)) + 
     -           cczlm*cczqm*(-2*(p1k + p1p2 - p1p3)*p1p3*p2k - 2*(p1k - 2*p1p3)*(p1k + p1p2 - p1p3)*p2p3 + 2*p1p3*p2k*p2p3 - 2*p1k*p2p3**2 + mlx2**2*p3k + 
     -              2*(p1p2*(p1k + p1p2 - p1p3) + (p1p2 - 2*p1p3)*p2p3)*p3k + 
     -              mlx2*(2*p1p3**2 - p1k*(2*p1p3 + 3*p2p3 + 2*p3k) + p1p3*(-3*p2k + 6*p2p3 + 4*p3k) + p3k*(3*p1p2 - 2*p2k + 4*(p2p3 + p3k)))) + 
     -           cczlp*cczqp*(-2*(p1k + p1p2 - p1p3)*p1p3*p2k - 2*(p1k - 2*p1p3)*(p1k + p1p2 - p1p3)*p2p3 + 2*p1p3*p2k*p2p3 - 2*p1k*p2p3**2 + mlx2**2*p3k + 
     -              2*(p1p2*(p1k + p1p2 - p1p3) + (p1p2 - 2*p1p3)*p2p3)*p3k + 
     -              mlx2*(2*p1p3**2 - p1k*(2*p1p3 + 3*p2p3 + 2*p3k) + p1p3*(-3*p2k + 6*p2p3 + 4*p3k) + p3k*(3*p1p2 - 2*p2k + 4*(p2p3 + p3k))))) - 
     -        cl*cq*d2k*d4k*DDAFSR*(cczlp*cczqm*(4*p1p3*(p1p2 - p2p3)*(p1k + p1p2 + 2*p2k - p2p3 - p3k) + mlx2**2*(6*p1p3 + 2*p2p3 + p3k) + 
     -              mlx2*(11*p1p3*p2k - 10*p1p3*p2p3 + 2*p2k*p2p3 - 2*p2p3**2 + p1k*(6*p1p3 + p2p3) - 2*(3*p1p3 + p2p3)*p3k + p1p2*(10*p1p3 + 2*p2p3 + p3k))) + 
     -           cczlm*cczqp*(4*p1p3*(p1p2 - p2p3)*(p1k + p1p2 + 2*p2k - p2p3 - p3k) + mlx2**2*(6*p1p3 + 2*p2p3 + p3k) + 
     -              mlx2*(11*p1p3*p2k - 10*p1p3*p2p3 + 2*p2k*p2p3 - 2*p2p3**2 + p1k*(6*p1p3 + p2p3) - 2*(3*p1p3 + p2p3)*p3k + p1p2*(10*p1p3 + 2*p2p3 + p3k))) + 
     -           cczlm*cczqm*(mlx2**2*(2*p1p3 + 6*p2p3 + 3*p3k) + mlx2*(2*p1p2*p1p3 + p1p3*p2k - 6*p1p3*p2p3 + 6*p2k*p2p3 - 6*p2p3**2 - 4*(p1p3 + 2*p2p3)*p3k + 
     -                 5*p1p2*(2*p2p3 + p3k) + p1k*(2*p1p3 + 7*p2p3 + 2*p3k)) + 
     -              2*(p1k**2*p2p3 + p1p2**2*(2*p2p3 + p3k) + p1p3*(p1p3*p2k - p2k*p2p3 + 2*p2p3*(p2p3 + p3k)) - 
     -                 p1k*(p1p3*(p2k + p2p3) - p1p2*(3*p2p3 + p3k) + p2p3*(p2p3 + 2*p3k)) - p1p2*(p1p3*(p2k + 2*p2p3 + p3k) + p2p3*(-2*p2k + 2*p2p3 + 3*p3k)))) + 
     -           cczlp*cczqp*(mlx2**2*(2*p1p3 + 6*p2p3 + 3*p3k) + mlx2*(2*p1p2*p1p3 + p1p3*p2k - 6*p1p3*p2p3 + 6*p2k*p2p3 - 6*p2p3**2 - 4*(p1p3 + 2*p2p3)*p3k + 
     -                 5*p1p2*(2*p2p3 + p3k) + p1k*(2*p1p3 + 7*p2p3 + 2*p3k)) + 
     -              2*(p1k**2*p2p3 + p1p2**2*(2*p2p3 + p3k) + p1p3*(p1p3*p2k - p2k*p2p3 + 2*p2p3*(p2p3 + p3k)) - 
     -                 p1k*(p1p3*(p2k + p2p3) - p1p2*(3*p2p3 + p3k) + p2p3*(p2p3 + 2*p3k)) - p1p2*(p1p3*(p2k + 2*p2p3 + p3k) + p2p3*(-2*p2k + 2*p2p3 + 3*p3k))))) - 
     -        d2k*d4k*DDZFSR*(cczlp*cczqm*dczqm*(2*dczlp*p1p3*(2*mlx2**2 + mlx2*(3*p1k + 4*p1p2 + 5*p2k - 4*p2p3 - 3*p3k) + 2*(p1p2 - p2p3)*(p1k + p1p2 + 2*p2k - p2p3 - p3k)) + 
     -              dczlm*mlx2*(p1p3*p2k + p1k*p2p3 - 2*p1p3*p2p3 + 2*p2k*p2p3 - 2*p2p3**2 - 2*p2p3*p3k + mlx2*(2*(p1p3 + p2p3) + p3k) + p1p2*(2*(p1p3 + p2p3) + p3k))) + 
     -           cczlm*cczqp*dczqp*(2*dczlm*p1p3*(2*mlx2**2 + mlx2*(3*p1k + 4*p1p2 + 5*p2k - 4*p2p3 - 3*p3k) + 2*(p1p2 - p2p3)*(p1k + p1p2 + 2*p2k - p2p3 - p3k)) + 
     -              dczlp*mlx2*(p1p3*p2k + p1k*p2p3 - 2*p1p3*p2p3 + 2*p2k*p2p3 - 2*p2p3**2 - 2*p2p3*p3k + mlx2*(2*(p1p3 + p2p3) + p3k) + p1p2*(2*(p1p3 + p2p3) + p3k))) + 
     -           cczlm*cczqm*dczqm*(dczlp*mlx2*(2*p1k*p1p3 + 2*p1p2*p1p3 + 3*p1p3*p2k + 3*p1k*p2p3 + 2*p1p2*p2p3 - 2*p1p3*p2p3 + 4*p2k*p2p3 - 2*p2p3**2 + 
     -                 (p1p2 - 2*(p1p3 + 2*p2p3))*p3k + mlx2*(2*(p1p3 + p2p3) + p3k)) + 
     -              2*dczlm*(-(p1p2*p1p3*p2k) + p1p3**2*p2k + p1k**2*p2p3 + 2*p1p2**2*p2p3 - 2*p1p2*p1p3*p2p3 + 2*p1p2*p2k*p2p3 - p1p3*p2k*p2p3 - 2*p1p2*p2p3**2 + 2*p1p3*p2p3**2 + 
     -                 (p1p2**2 + 2*p1p3*p2p3 - p1p2*(p1p3 + 3*p2p3))*p3k + mlx2**2*(2*p2p3 + p3k) - p1k*(p1p3*(p2k + p2p3) - p1p2*(3*p2p3 + p3k) + p2p3*(p2p3 + 2*p3k)) + 
     -                 mlx2*((p1k + 2*p1p2)*(2*p2p3 + p3k) - p1p3*(p2k + 2*p2p3 + p3k) + p2p3*(p2k - 2*(p2p3 + p3k))))) + 
     -           cczlp*cczqp*dczqp*(dczlm*mlx2*(2*p1k*p1p3 + 2*p1p2*p1p3 + 3*p1p3*p2k + 3*p1k*p2p3 + 2*p1p2*p2p3 - 2*p1p3*p2p3 + 4*p2k*p2p3 - 2*p2p3**2 + 
     -                 (p1p2 - 2*(p1p3 + 2*p2p3))*p3k + mlx2*(2*(p1p3 + p2p3) + p3k)) + 
     -              2*dczlp*(-(p1p2*p1p3*p2k) + p1p3**2*p2k + p1k**2*p2p3 + 2*p1p2**2*p2p3 - 2*p1p2*p1p3*p2p3 + 2*p1p2*p2k*p2p3 - p1p3*p2k*p2p3 - 2*p1p2*p2p3**2 + 2*p1p3*p2p3**2 + 
     -                 (p1p2**2 + 2*p1p3*p2p3 - p1p2*(p1p3 + 3*p2p3))*p3k + mlx2**2*(2*p2p3 + p3k) - p1k*(p1p3*(p2k + p2p3) - p1p2*(3*p2p3 + p3k) + p2p3*(p2p3 + 2*p3k)) + 
     -                 mlx2*((p1k + 2*p1p2)*(2*p2p3 + p3k) - p1p3*(p2k + 2*p2p3 + p3k) + p2p3*(p2k - 2*(p2p3 + p3k))))))) + 
     -     CDZFSR*cl*cq*(-(cl*cq*d2k*d3k*DDAISR*ep1p2p3k*(cczlp*(3*cczqm*mlx2 - cczqp*mlx2 + 2*cczqm*(p1p2 + p1p3 + p2k - p2p3)) + 
     -             cczlm*(cczqm*mlx2 - 3*cczqp*mlx2 - 2*cczqp*(p1p2 + p1p3 + p2k - p2p3)))) + 
     -        cl*cq*d1k*d4k*DDAISR*ep1p2p3k*(cczlp*(3*cczqm*mlx2 - cczqp*mlx2 + 2*cczqm*(p1p2 + p1p3 + p2k - p2p3)) + 
     -           cczlm*(cczqm*mlx2 - 3*cczqp*mlx2 - 2*cczqp*(p1p2 + p1p3 + p2k - p2p3))) - 
     -        d2k*d3k*DDZISR*ep1p2p3k*(cczlm*cczqm*dczlp*dczqm*mlx2 - cczlp*cczqp*dczlm*dczqp*mlx2 - cczlm*cczqp*dczqp*(dczlp*mlx2 + 2*dczlm*(mlx2 + p1p2 + p1p3 + p2k - p2p3)) + 
     -           cczlp*cczqm*dczqm*(dczlm*mlx2 + 2*dczlp*(mlx2 + p1p2 + p1p3 + p2k - p2p3))) + 
     -        d1k*d4k*DDZISR*ep1p2p3k*(cczlm*cczqm*dczlp*dczqm*mlx2 - cczlp*cczqp*dczlm*dczqp*mlx2 - cczlm*cczqp*dczqp*(dczlp*mlx2 + 2*dczlm*(mlx2 + p1p2 + p1p3 + p2k - p2p3)) + 
     -           cczlp*cczqm*dczqm*(dczlm*mlx2 + 2*dczlp*(mlx2 + p1p2 + p1p3 + p2k - p2p3))) - 
     -        cl*cq*d1k*d3k*DDAISR*ep1p2p3k*(cczlm*(3*cczqm*mlx2 - cczqp*mlx2 + 2*cczqm*(p1k + p1p2 - p1p3 + p2p3)) + 
     -           cczlp*(cczqm*mlx2 - 3*cczqp*mlx2 - 2*cczqp*(p1k + p1p2 - p1p3 + p2p3))) + 
     -        cl*cq*d2k*d4k*DDAISR*ep1p2p3k*(cczlm*(3*cczqm*mlx2 - cczqp*mlx2 + 2*cczqm*(p1k + p1p2 - p1p3 + p2p3)) + 
     -           cczlp*(cczqm*mlx2 - 3*cczqp*mlx2 - 2*cczqp*(p1k + p1p2 - p1p3 + p2p3))) - 
     -        d1k*d3k*DDZISR*ep1p2p3k*(cczlp*cczqm*dczlm*dczqm*mlx2 - cczlm*cczqp*dczlp*dczqp*mlx2 + cczlm*cczqm*dczqm*(dczlp*mlx2 + 2*dczlm*(mlx2 + p1k + p1p2 - p1p3 + p2p3)) - 
     -           cczlp*cczqp*dczqp*(dczlm*mlx2 + 2*dczlp*(mlx2 + p1k + p1p2 - p1p3 + p2p3))) + 
     -        d2k*d4k*DDZISR*ep1p2p3k*(cczlp*cczqm*dczlm*dczqm*mlx2 - cczlm*cczqp*dczlp*dczqp*mlx2 + cczlm*cczqm*dczqm*(dczlp*mlx2 + 2*dczlm*(mlx2 + p1k + p1p2 - p1p3 + p2p3)) - 
     -           cczlp*cczqp*dczqp*(dczlm*mlx2 + 2*dczlp*(mlx2 + p1k + p1p2 - p1p3 + p2p3))) - 
     -        2*cl**2*d1k**2*DDAFSR*(cczlm*cczqm*(-2*p1k*p2p3*(p1k + p2k - p3k) + 2*mlx2*p2p3*(p1p2 - p1p3 + p2k - p3k) + mlx2**2*(p1p3 + 3*p2p3 + p3k) + 
     -              mlx2*p1k*(p1p3 + 5*p2p3 + p3k)) + cczlp*cczqp*(-2*p1k*p2p3*(p1k + p2k - p3k) + 2*mlx2*p2p3*(p1p2 - p1p3 + p2k - p3k) + mlx2**2*(p1p3 + 3*p2p3 + p3k) + 
     -              mlx2*p1k*(p1p3 + 5*p2p3 + p3k)) + cczlp*cczqm*(mlx2*p1k*(p1p3 + p2p3 - p3k) - 2*p1k*(p1p2 + p2k - p2p3)*p3k + 2*mlx2*(p1p2 + p2k - p2p3)*(p1p3 + p3k) + 
     -              mlx2**2*(3*p1p3 + p2p3 + 3*p3k)) + cczlm*cczqp*(mlx2*p1k*(p1p3 + p2p3 - p3k) - 2*p1k*(p1p2 + p2k - p2p3)*p3k + 2*mlx2*(p1p2 + p2k - p2p3)*(p1p3 + p3k) + 
     -              mlx2**2*(3*p1p3 + p2p3 + 3*p3k))) + cl*cq*d1k*d4k*DDAISR*
     -         (cczlp*cczqm*(mlx2**2*(6*p1p3 + 2*p2p3 + 3*p3k) + mlx2*(4*p1k*p1p3 + 10*p1p2*p1p3 - 6*p1p3**2 + 5*p1p3*p2k - p1k*p2p3 + 2*p1p2*p2p3 - 6*p1p3*p2p3 + 
     -                 (5*p1p2 - 6*p1p3 + 2*p2k - 2*p2p3)*p3k) + 2*(p1p3*(2*p1p2 + p2k)*(p1p2 - p1p3 + p2k) + p1p3*(-2*p1p2 + 2*p1p3 - p2k)*p2p3 + 
     -                 p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + (p1p2**2 + p1p2*(-3*p1p3 + p2k - p2p3) + 2*p1p3*(-p2k + p2p3))*p3k)) + 
     -           cczlm*cczqp*(mlx2**2*(6*p1p3 + 2*p2p3 + 3*p3k) + mlx2*(4*p1k*p1p3 + 10*p1p2*p1p3 - 6*p1p3**2 + 5*p1p3*p2k - p1k*p2p3 + 2*p1p2*p2p3 - 6*p1p3*p2p3 + 
     -                 (5*p1p2 - 6*p1p3 + 2*p2k - 2*p2p3)*p3k) + 2*(p1p3*(2*p1p2 + p2k)*(p1p2 - p1p3 + p2k) + p1p3*(-2*p1p2 + 2*p1p3 - p2k)*p2p3 + 
     -                 p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + (p1p2**2 + p1p2*(-3*p1p3 + p2k - p2p3) + 2*p1p3*(-p2k + p2p3))*p3k)) + 
     -           cczlm*cczqm*(4*(p1p2 - p1p3)*p2p3*(2*p1k + p1p2 - p1p3 + p2k - p3k) + mlx2**2*(2*p1p3 + 6*p2p3 + p3k) + 
     -              mlx2*(4*p1k*p1p3 + 2*p1p2*p1p3 - 2*p1p3**2 + 3*p1p3*p2k + 13*p1k*p2p3 + 10*p1p2*p2p3 - 10*p1p3*p2p3 + 8*p2k*p2p3 + (p1p2 - 4*(p1p3 + 2*p2p3))*p3k)) + 
     -           cczlp*cczqp*(4*(p1p2 - p1p3)*p2p3*(2*p1k + p1p2 - p1p3 + p2k - p3k) + mlx2**2*(2*p1p3 + 6*p2p3 + p3k) + 
     -              mlx2*(4*p1k*p1p3 + 2*p1p2*p1p3 - 2*p1p3**2 + 3*p1p3*p2k + 13*p1k*p2p3 + 10*p1p2*p2p3 - 10*p1p3*p2p3 + 8*p2k*p2p3 + (p1p2 - 4*(p1p3 + 2*p2p3))*p3k))) + 
     -        d2k*d3k*DDZISR*(cczlp*cczqm*dczqm*(2*dczlp*(-(p1p3*p2k*(mlx2 + p1p2 + p1p3 + p2k)) + 
     -                 (-(mlx2*p1k) - p1k*p1p2 + 2*mlx2*p1p3 + p1k*p1p3 + 2*p1p2*p1p3 - p1k*p2k + 3*p1p3*p2k)*p2p3 + (p1k - 2*p1p3)*p2p3**2 + 
     -                 (mlx2*(p1p2 + p1p3) + p1p2*(p1p2 + p1p3 + p2k) - (p1p2 + 2*p1p3)*p2p3)*p3k) + 
     -              dczlm*mlx2*(-(p1p3*(p2k - 2*p2p3)) - p1k*p2p3 + (mlx2 + p1p2)*p3k + 2*p2p3*(-p2k + p2p3 + p3k))) + 
     -           cczlm*cczqp*dczqp*(2*dczlm*(-(p1p3*p2k*(mlx2 + p1p2 + p1p3 + p2k)) + (-(mlx2*p1k) - p1k*p1p2 + 2*mlx2*p1p3 + p1k*p1p3 + 2*p1p2*p1p3 - p1k*p2k + 3*p1p3*p2k)*p2p3 + 
     -                 (p1k - 2*p1p3)*p2p3**2 + (mlx2*(p1p2 + p1p3) + p1p2*(p1p2 + p1p3 + p2k) - (p1p2 + 2*p1p3)*p2p3)*p3k) + 
     -              dczlp*mlx2*(-(p1p3*(p2k - 2*p2p3)) - p1k*p2p3 + (mlx2 + p1p2)*p3k + 2*p2p3*(-p2k + p2p3 + p3k))) + 
     -           cczlp*cczqp*dczqp*(2*dczlp*(mlx2 + p1k + p1p2 - p1p3)*(mlx2*p3k - 2*(p2k - p2p3)*(p2p3 + p3k)) + 
     -              dczlm*mlx2*(-(p1p3*p2k) + 2*p2p3**2 + (mlx2 + p1p2)*p3k + 4*p2p3*p3k + 4*p3k**2 + 2*p1p3*(p2p3 + p3k) - 2*p2k*(p2p3 + p3k) - p1k*(p2p3 + 2*p3k))) + 
     -           cczlm*cczqm*dczqm*(2*dczlm*(mlx2 + p1k + p1p2 - p1p3)*(mlx2*p3k - 2*(p2k - p2p3)*(p2p3 + p3k)) + 
     -              dczlp*mlx2*(-(p1p3*p2k) + 2*p2p3**2 + (mlx2 + p1p2)*p3k + 4*p2p3*p3k + 4*p3k**2 + 2*p1p3*(p2p3 + p3k) - 2*p2k*(p2p3 + p3k) - p1k*(p2p3 + 2*p3k)))) + 
     -        cl*cq*d2k*d3k*DDAISR*(cczlm*cczqm*(3*mlx2**2*p3k - 4*(p1k + p1p2 - p1p3)*(p2k - p2p3)*(p2p3 + p3k) + 
     -              mlx2*(-(p1p3*(p2k - 2*p2p3)) - p1k*p2p3 + 6*p2p3**2 + 3*p1p2*p3k + 8*p2p3*p3k + 4*p3k**2 - 6*p2k*(p2p3 + p3k))) + 
     -           cczlp*cczqp*(3*mlx2**2*p3k - 4*(p1k + p1p2 - p1p3)*(p2k - p2p3)*(p2p3 + p3k) + 
     -              mlx2*(-(p1p3*(p2k - 2*p2p3)) - p1k*p2p3 + 6*p2p3**2 + 3*p1p2*p3k + 8*p2p3*p3k + 4*p3k**2 - 6*p2k*(p2p3 + p3k))) + 
     -           cczlp*cczqm*(mlx2**2*p3k + 2*(-(p1p3*p2k*(p1p2 + p1p3 + p2k)) - p1k*(p1p2 - p1p3 + p2k)*p2p3 + p1p3*(2*p1p2 + 3*p2k)*p2p3 + (p1k - 2*p1p3)*p2p3**2 + 
     -                 p1p2*(p1p2 + p1p3 + p2k)*p3k - (p1p2 + 2*p1p3)*p2p3*p3k) + mlx2*(-3*p1k*p2p3 + 3*p1p2*p3k + 2*p2p3*(-p2k + p2p3 + p3k) + p1p3*(-3*p2k + 6*p2p3 + 2*p3k))) + 
     -           cczlm*cczqp*(mlx2**2*p3k + 2*(-(p1p3*p2k*(p1p2 + p1p3 + p2k)) - p1k*(p1p2 - p1p3 + p2k)*p2p3 + p1p3*(2*p1p2 + 3*p2k)*p2p3 + (p1k - 2*p1p3)*p2p3**2 + 
     -                 p1p2*(p1p2 + p1p3 + p2k)*p3k - (p1p2 + 2*p1p3)*p2p3*p3k) + mlx2*(-3*p1k*p2p3 + 3*p1p2*p3k + 2*p2p3*(-p2k + p2p3 + p3k) + p1p3*(-3*p2k + 6*p2p3 + 2*p3k)))) - 
     -        cl*cq*d1k*d3k*DDAISR*(cczlm*cczqm*(-2*(p1k + p1p2 - p1p3)*p1p3*p2k - 2*(p1k - 2*p1p3)*(p1k + p1p2 - p1p3)*p2p3 + 2*p1p3*p2k*p2p3 - 2*p1k*p2p3**2 + mlx2**2*p3k + 
     -              2*(p1p2*(p1k + p1p2 - p1p3) + (p1p2 - 2*p1p3)*p2p3)*p3k + mlx2*(-(p1k*(2*p1p3 + 3*p2p3)) + p1p3*(2*p1p3 - 3*p2k + 6*p2p3) + 3*p1p2*p3k + 2*(p1p3 + p2p3)*p3k)) + 
     -           cczlp*cczqp*(-2*(p1k + p1p2 - p1p3)*p1p3*p2k - 2*(p1k - 2*p1p3)*(p1k + p1p2 - p1p3)*p2p3 + 2*p1p3*p2k*p2p3 - 2*p1k*p2p3**2 + mlx2**2*p3k + 
     -              2*(p1p2*(p1k + p1p2 - p1p3) + (p1p2 - 2*p1p3)*p2p3)*p3k + mlx2*(-(p1k*(2*p1p3 + 3*p2p3)) + p1p3*(2*p1p3 - 3*p2k + 6*p2p3) + 3*p1p2*p3k + 2*(p1p3 + p2p3)*p3k)) + 
     -           cczlp*cczqm*(3*mlx2**2*p3k - 4*(p1k - p1p3)*(p1p2 + p2k - p2p3)*(p1p3 + p3k) + 
     -              mlx2*(p1p3*(6*p1p3 - p2k + 2*p2p3) + 3*p1p2*p3k + 8*p1p3*p3k + 4*p3k**2 - p1k*(6*p1p3 + p2p3 + 6*p3k))) + 
     -           cczlm*cczqp*(3*mlx2**2*p3k - 4*(p1k - p1p3)*(p1p2 + p2k - p2p3)*(p1p3 + p3k) + 
     -              mlx2*(p1p3*(6*p1p3 - p2k + 2*p2p3) + 3*p1p2*p3k + 8*p1p3*p3k + 4*p3k**2 - p1k*(6*p1p3 + p2p3 + 6*p3k)))) + 
     -        d1k*d4k*DDZISR*(cczlp*cczqp*dczqp*(2*dczlp*p2p3*(2*mlx2**2 + mlx2*(5*p1k + 4*p1p2 - 4*p1p3 + 3*p2k - 3*p3k) + 2*(p1p2 - p1p3)*(2*p1k + p1p2 - p1p3 + p2k - p3k)) + 
     -              dczlm*mlx2*(2*mlx2*p1p3 + 4*p1k*p1p3 + 2*p1p2*p1p3 - 2*p1p3**2 + 3*p1p3*p2k + 2*mlx2*p2p3 + 3*p1k*p2p3 + 2*p1p2*p2p3 - 2*p1p3*p2p3 + 2*p2k*p2p3 + 
     -                 (mlx2 + p1p2 - 4*p1p3 - 2*p2p3)*p3k)) + cczlm*cczqm*dczqm*
     -            (2*dczlm*p2p3*(2*mlx2**2 + mlx2*(5*p1k + 4*p1p2 - 4*p1p3 + 3*p2k - 3*p3k) + 2*(p1p2 - p1p3)*(2*p1k + p1p2 - p1p3 + p2k - p3k)) + 
     -              dczlp*mlx2*(2*mlx2*p1p3 + 4*p1k*p1p3 + 2*p1p2*p1p3 - 2*p1p3**2 + 3*p1p3*p2k + 2*mlx2*p2p3 + 3*p1k*p2p3 + 2*p1p2*p2p3 - 2*p1p3*p2p3 + 2*p2k*p2p3 + 
     -                 (mlx2 + p1p2 - 4*p1p3 - 2*p2p3)*p3k)) + cczlm*cczqp*dczqp*
     -            (dczlp*mlx2*(2*p1p2*p1p3 - 2*p1p3**2 + p1p3*p2k + 2*p1p2*p2p3 - 2*p1p3*p2p3 + p1k*(2*p1p3 + p2p3) + p1p2*p3k - 2*p1p3*p3k + mlx2*(2*(p1p3 + p2p3) + p3k)) + 
     -              2*dczlm*(p1p3*(2*p1p2 + p2k)*(p1p2 - p1p3 + p2k) + p1p3*(-2*p1p2 + 2*p1p3 - p2k)*p2p3 + p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + 
     -                 (p1p2**2 + p1p2*(-3*p1p3 + p2k - p2p3) + 2*p1p3*(-p2k + p2p3))*p3k + mlx2**2*(2*p1p3 + p3k) + 
     -                 mlx2*(p1k*(p1p3 - p2p3) - 2*p1p3*(-2*p1p2 + p1p3 - p2k + p2p3) + (2*p1p2 - 2*p1p3 + p2k - p2p3)*p3k))) + 
     -           cczlp*cczqm*dczqm*(dczlm*mlx2*(2*p1p2*p1p3 - 2*p1p3**2 + p1p3*p2k + 2*p1p2*p2p3 - 2*p1p3*p2p3 + p1k*(2*p1p3 + p2p3) + p1p2*p3k - 2*p1p3*p3k + 
     -                 mlx2*(2*(p1p3 + p2p3) + p3k)) + 2*dczlp*(p1p3*(2*p1p2 + p2k)*(p1p2 - p1p3 + p2k) + p1p3*(-2*p1p2 + 2*p1p3 - p2k)*p2p3 + 
     -                 p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + (p1p2**2 + p1p2*(-3*p1p3 + p2k - p2p3) + 2*p1p3*(-p2k + p2p3))*p3k + mlx2**2*(2*p1p3 + p3k) + 
     -                 mlx2*(p1k*(p1p3 - p2p3) - 2*p1p3*(-2*p1p2 + p1p3 - p2k + p2p3) + (2*p1p2 - 2*p1p3 + p2k - p2p3)*p3k)))) - 
     -        2*cl**2*d2k**2*DDAFSR*(cczlp*cczqm*(-2*p1p3*p2k*(p1k + p2k - p3k) + mlx2**2*(3*p1p3 + p2p3 + p3k) + 
     -              mlx2*(2*p1k*p1p3 + 2*p1p2*p1p3 + 5*p1p3*p2k - 2*p1p3*p2p3 + p2k*p2p3 - 2*p1p3*p3k + p2k*p3k)) + 
     -           cczlm*cczqp*(-2*p1p3*p2k*(p1k + p2k - p3k) + mlx2**2*(3*p1p3 + p2p3 + p3k) + 
     -              mlx2*(2*p1k*p1p3 + 2*p1p2*p1p3 + 5*p1p3*p2k - 2*p1p3*p2p3 + p2k*p2p3 - 2*p1p3*p3k + p2k*p3k)) + 
     -           cczlm*cczqm*(-2*(p1k + p1p2 - p1p3)*p2k*p3k + mlx2**2*(p1p3 + 3*(p2p3 + p3k)) + 
     -              mlx2*(p2k*(p2p3 - p3k) + 2*(p1k + p1p2)*(p2p3 + p3k) + p1p3*(p2k - 2*(p2p3 + p3k)))) + 
     -           cczlp*cczqp*(-2*(p1k + p1p2 - p1p3)*p2k*p3k + mlx2**2*(p1p3 + 3*(p2p3 + p3k)) + mlx2*(p2k*(p2p3 - p3k) + 2*(p1k + p1p2)*(p2p3 + p3k) + p1p3*(p2k - 2*(p2p3 + p3k)))))
     -          - d1k*d3k*DDZISR*(cczlp*cczqm*dczqm*(2*dczlp*(mlx2 + p1p2 + p2k - p2p3)*(mlx2*p3k - 2*(p1k - p1p3)*(p1p3 + p3k)) + 
     -              dczlm*mlx2*(p1p3*(2*p1p3 - p2k + 2*p2p3) + (mlx2 + p1p2 + 4*p1p3 - 2*p2k + 2*p2p3)*p3k + 4*p3k**2 - p1k*(2*p1p3 + p2p3 + 2*p3k))) + 
     -           cczlm*cczqp*dczqp*(2*dczlm*(mlx2 + p1p2 + p2k - p2p3)*(mlx2*p3k - 2*(p1k - p1p3)*(p1p3 + p3k)) + 
     -              dczlp*mlx2*(p1p3*(2*p1p3 - p2k + 2*p2p3) + (mlx2 + p1p2 + 4*p1p3 - 2*p2k + 2*p2p3)*p3k + 4*p3k**2 - p1k*(2*p1p3 + p2p3 + 2*p3k))) + 
     -           cczlp*cczqp*dczqp*(2*dczlp*(-((mlx2 + p1k + p1p2 - p1p3)*p1p3*p2k) - (p1k - 2*p1p3)*(mlx2 + p1k + p1p2 - p1p3)*p2p3 + p1p3*p2k*p2p3 - p1k*p2p3**2 + 
     -                 p1p2*(mlx2 + p1k + p1p2 - p1p3)*p3k + (mlx2 + p1p2 - 2*p1p3)*p2p3*p3k) + 
     -              dczlm*mlx2*(-(p1k*(2*p1p3 + p2p3)) + (mlx2 + p1p2)*p3k + p1p3*(2*p1p3 - p2k + 2*(p2p3 + p3k)))) + 
     -           cczlm*cczqm*dczqm*(2*dczlm*(-((mlx2 + p1k + p1p2 - p1p3)*p1p3*p2k) - (p1k - 2*p1p3)*(mlx2 + p1k + p1p2 - p1p3)*p2p3 + p1p3*p2k*p2p3 - p1k*p2p3**2 + 
     -                 p1p2*(mlx2 + p1k + p1p2 - p1p3)*p3k + (mlx2 + p1p2 - 2*p1p3)*p2p3*p3k) + 
     -              dczlp*mlx2*(-(p1k*(2*p1p3 + p2p3)) + (mlx2 + p1p2)*p3k + p1p3*(2*p1p3 - p2k + 2*(p2p3 + p3k))))) + 
     -        2*cl**2*d1k*d2k*DDAFSR*(cczlm*(2*cczqp*(p1p3*(2*p1p2**2 + p1p2*(3*p2k - 2*p2p3) + p2k*(p1p3 + p2k - p2p3)) + p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + 
     -                 p1p2*(p1p2 - p1p3 + p2k - p2p3)*p3k) + cczqp*mlx2*
     -               (3*p1k*p1p3 + 6*p1p2*p1p3 + p1p3*p2k - p1k*p2p3 + 2*p1p2*p2p3 + p2k*p2p3 - (p1k - 4*p1p2 + p2k)*p3k + 2*p3k**2) + 
     -              cczqm*mlx2*(-(p1p3*p2k) + 3*p2k*p2p3 + p1k*(p1p3 + p2p3 - p3k) - p2k*p3k + 2*p3k**2 + 2*p1p2*(p1p3 + 3*p2p3 + 2*p3k)) + 
     -              2*cczqm*(p1p3*p2k*(p1p3 - p2p3) + p1k**2*p2p3 + p1p2**2*(2*p2p3 + p3k) + p1k*(3*p1p2*p2p3 + p2p3**2 - p1p3*(p2k + p2p3) + p1p2*p3k) - 
     -                 p1p2*(p2p3*(-2*p2k + p3k) + p1p3*(p2k + 2*p2p3 + p3k)))) + 
     -           cczlp*(2*cczqm*(p1p3*(2*p1p2**2 + p1p2*(3*p2k - 2*p2p3) + p2k*(p1p3 + p2k - p2p3)) + p1k*(2*p1p2*p1p3 - (p1p2 + p1p3 + p2k)*p2p3 + p2p3**2) + 
     -                 p1p2*(p1p2 - p1p3 + p2k - p2p3)*p3k) + cczqm*mlx2*
     -               (3*p1k*p1p3 + 6*p1p2*p1p3 + p1p3*p2k - p1k*p2p3 + 2*p1p2*p2p3 + p2k*p2p3 - (p1k - 4*p1p2 + p2k)*p3k + 2*p3k**2) + 
     -              cczqp*mlx2*(-(p1p3*p2k) + 3*p2k*p2p3 + p1k*(p1p3 + p2p3 - p3k) - p2k*p3k + 2*p3k**2 + 2*p1p2*(p1p3 + 3*p2p3 + 2*p3k)) + 
     -              2*cczqp*(p1p3*p2k*(p1p3 - p2p3) + p1k**2*p2p3 + p1p2**2*(2*p2p3 + p3k) + p1k*(3*p1p2*p2p3 + p2p3**2 - p1p3*(p2k + p2p3) + p1p2*p3k) - 
     -                 p1p2*(p2p3*(-2*p2k + p3k) + p1p3*(p2k + 2*p2p3 + p3k))))) - 
     -        cl*cq*d2k*d4k*DDAISR*(cczlp*cczqm*(4*p1p3*(p1p2 - p2p3)*(p1k + p1p2 + 2*p2k - p2p3 - p3k) + mlx2**2*(6*p1p3 + 2*p2p3 + p3k) + 
     -              mlx2*(8*p1k*p1p3 + 10*p1p2*p1p3 + 13*p1p3*p2k + 3*p1k*p2p3 + 2*p1p2*p2p3 - 10*p1p3*p2p3 + 4*p2k*p2p3 - 2*p2p3**2 + (p1p2 - 4*(2*p1p3 + p2p3))*p3k)) + 
     -           cczlm*cczqp*(4*p1p3*(p1p2 - p2p3)*(p1k + p1p2 + 2*p2k - p2p3 - p3k) + mlx2**2*(6*p1p3 + 2*p2p3 + p3k) + 
     -              mlx2*(8*p1k*p1p3 + 10*p1p2*p1p3 + 13*p1p3*p2k + 3*p1k*p2p3 + 2*p1p2*p2p3 - 10*p1p3*p2p3 + 4*p2k*p2p3 - 2*p2p3**2 + (p1p2 - 4*(2*p1p3 + p2p3))*p3k)) + 
     -           cczlm*cczqm*(mlx2**2*(2*p1p3 + 6*p2p3 + 3*p3k) + mlx2*(2*p1p2*p1p3 + 4*p2k*p2p3 - 6*p2p3*(p2p3 + p3k) + 5*p1p2*(2*p2p3 + p3k) + p1k*(5*p2p3 + 2*p3k) - 
     -                 p1p3*(p2k + 6*p2p3 + 2*p3k)) + 2*(p1k**2*p2p3 + p1p2**2*(2*p2p3 + p3k) + p1p3*(p1p3*p2k - p2k*p2p3 + 2*p2p3*(p2p3 + p3k)) - 
     -                 p1k*(p1p3*(p2k + p2p3) - p1p2*(3*p2p3 + p3k) + p2p3*(p2p3 + 2*p3k)) - p1p2*(p1p3*(p2k + 2*p2p3 + p3k) + p2p3*(-2*p2k + 2*p2p3 + 3*p3k)))) + 
     -           cczlp*cczqp*(mlx2**2*(2*p1p3 + 6*p2p3 + 3*p3k) + mlx2*(2*p1p2*p1p3 + 4*p2k*p2p3 - 6*p2p3*(p2p3 + p3k) + 5*p1p2*(2*p2p3 + p3k) + p1k*(5*p2p3 + 2*p3k) - 
     -                 p1p3*(p2k + 6*p2p3 + 2*p3k)) + 2*(p1k**2*p2p3 + p1p2**2*(2*p2p3 + p3k) + p1p3*(p1p3*p2k - p2k*p2p3 + 2*p2p3*(p2p3 + p3k)) - 
     -                 p1k*(p1p3*(p2k + p2p3) - p1p2*(3*p2p3 + p3k) + p2p3*(p2p3 + 2*p3k)) - p1p2*(p1p3*(p2k + 2*p2p3 + p3k) + p2p3*(-2*p2k + 2*p2p3 + 3*p3k))))) - 
     -        d2k*d4k*DDZISR*(cczlp*cczqm*dczqm*(2*dczlp*p1p3*(2*mlx2**2 + mlx2*(3*p1k + 4*p1p2 + 5*p2k - 4*p2p3 - 3*p3k) + 2*(p1p2 - p2p3)*(p1k + p1p2 + 2*p2k - p2p3 - p3k)) + 
     -              dczlm*mlx2*(2*mlx2*p1p3 + 2*p1k*p1p3 + 2*p1p2*p1p3 + 3*p1p3*p2k + 2*mlx2*p2p3 + 3*p1k*p2p3 + 2*p1p2*p2p3 - 2*p1p3*p2p3 + 4*p2k*p2p3 - 2*p2p3**2 + 
     -                 (mlx2 + p1p2 - 2*p1p3 - 4*p2p3)*p3k)) + cczlm*cczqp*dczqp*
     -            (2*dczlm*p1p3*(2*mlx2**2 + mlx2*(3*p1k + 4*p1p2 + 5*p2k - 4*p2p3 - 3*p3k) + 2*(p1p2 - p2p3)*(p1k + p1p2 + 2*p2k - p2p3 - p3k)) + 
     -              dczlp*mlx2*(2*mlx2*p1p3 + 2*p1k*p1p3 + 2*p1p2*p1p3 + 3*p1p3*p2k + 2*mlx2*p2p3 + 3*p1k*p2p3 + 2*p1p2*p2p3 - 2*p1p3*p2p3 + 4*p2k*p2p3 - 2*p2p3**2 + 
     -                 (mlx2 + p1p2 - 2*p1p3 - 4*p2p3)*p3k)) + cczlm*cczqm*dczqm*
     -            (dczlp*mlx2*(p1p3*p2k + p1k*p2p3 - 2*p1p3*p2p3 + 2*p2k*p2p3 - 2*p2p3**2 - 2*p2p3*p3k + mlx2*(2*(p1p3 + p2p3) + p3k) + p1p2*(2*(p1p3 + p2p3) + p3k)) + 
     -              2*dczlm*(-(p1p2*p1p3*p2k) + p1p3**2*p2k + p1k**2*p2p3 + 2*p1p2**2*p2p3 - 2*p1p2*p1p3*p2p3 + 2*p1p2*p2k*p2p3 - p1p3*p2k*p2p3 - 2*p1p2*p2p3**2 + 2*p1p3*p2p3**2 + 
     -                 (p1p2**2 + 2*p1p3*p2p3 - p1p2*(p1p3 + 3*p2p3))*p3k + mlx2**2*(2*p2p3 + p3k) - p1k*(p1p3*(p2k + p2p3) - p1p2*(3*p2p3 + p3k) + p2p3*(p2p3 + 2*p3k)) + 
     -                 mlx2*((p1k + 2*p1p2)*(2*p2p3 + p3k) - p1p3*(p2k + 2*p2p3 + p3k) + p2p3*(p2k - 2*(p2p3 + p3k))))) + 
     -           cczlp*cczqp*dczqp*(dczlm*mlx2*(p1p3*p2k + p1k*p2p3 - 2*p1p3*p2p3 + 2*p2k*p2p3 - 2*p2p3**2 - 2*p2p3*p3k + mlx2*(2*(p1p3 + p2p3) + p3k) + 
     -                 p1p2*(2*(p1p3 + p2p3) + p3k)) + 2*dczlp*(-(p1p2*p1p3*p2k) + p1p3**2*p2k + p1k**2*p2p3 + 2*p1p2**2*p2p3 - 2*p1p2*p1p3*p2p3 + 2*p1p2*p2k*p2p3 - p1p3*p2k*p2p3 - 
     -                 2*p1p2*p2p3**2 + 2*p1p3*p2p3**2 + (p1p2**2 + 2*p1p3*p2p3 - p1p2*(p1p3 + 3*p2p3))*p3k + mlx2**2*(2*p2p3 + p3k) - 
     -                 p1k*(p1p3*(p2k + p2p3) - p1p2*(3*p2p3 + p3k) + p2p3*(p2p3 + 2*p3k)) + 
     -                 mlx2*((p1k + 2*p1p2)*(2*p2p3 + p3k) - p1p3*(p2k + 2*p2p3 + p3k) + p2p3*(p2k - 2*(p2p3 + p3k))))))))
      
c.....mauro-pair b
      running_el2=dcmplx(em_alpha)*4.d0*pi
c.....mauro-pair e      

      amp2 = dble( matel*el2_scheme*conjg(el2_scheme) * running_el2 
     +             /4/3/(st_alpha/(2*pi)) )

      end
*
      subroutine setreal_ew_no_IFSR(p,fermion_flav,amp2)
      implicit none
      include 'nlegborn.h'
      include 'PhysPars.h'
      include 'pwhg_st.h'
      include 'pwhg_kn.h'
      include 'pwhg_physpar.h'
      include 'pwhg_math.h'
      include 'mathx.h'
*
c.....mauro-pair b
      include 'pwhg_em.h'
      real*8 running_el2
c.....mauro-pair e      

      
      real * 8 p(0:3,nlegreal)
      integer fermion_flav(nlegreal)
      real * 8 amp2
*

      real*8 mlep2
      common/leptmass/mlep2

*
      real*8 dotp
      external dotp
      
      real*8 chargeofparticle_local
      external chargeofparticle_local

      complex*16 e_
      external e_
*
      real*8 p1(0:3),p2(0:3),k1(0:3),k2(0:3),k(0:3)
      real*8 qq2,ql2
      complex*16 glm,glmd,glp,glpd
      complex*16 gqm,gqmd,gqp,gqpd
      complex*16 glm2,glp2
      complex*16 gqm2,gqp2
      real*8 ml2,ml4
      complex*16 mz2m1,mz2dm1,mz2m2
      real*8 s,sp,t,u
      real*8 s2,u2,t2
      real*8 k1k,k2k,p1k,p2k
      real*8 p1k2,p2k2
      real*8 k1k2,k2k2
      complex*16 dens,densd,dens2,densg
      complex*16 densp,denspd,densp2,denspg
      real*8 megammin

      integer ifirst
*
      data ifirst /0/
      save ifirst
      save glm,glp,glmd,glpd,glm2,glp2
      save mz2m1,mz2dm1,mz2m2,megammin

      ml2 = mlep2
      ml4 = ml2*ml2

      qq = chargeofparticle_local(fermion_flav(1))
      ql = chargeofparticle_local(fermion_flav(3))

      qq2 = qq**2
      ql2 = ql**2

      if (ifirst.eq.0) then
          ifirst = 1
          megammin = 1.d-5

          if (ql.ne.0d0) then
              glm = gl(0)
              glp = gl(1)
          else
              glm = gn(0)
              glp = gn(1)
          endif
          glmd = conjg(glm)
          glpd = conjg(glp)
          glm2 = glm*glmd
          glp2 = glp*glpd

          mz2m1  = 1d0/mz2 
          mz2dm1 = conjg(mz2m1)
          mz2m2  = mz2m1*mz2dm1
      endif

      if(scheme.eq.5) then
         if (ql.ne.0d0) then
            glm = gl(0)
            glp = gl(1)
         else
            glm = gn(0)
            glp = gn(1)
         endif
         glmd = conjg(glm)
         glpd = conjg(glp)
         glm2 = glm*glmd
         glp2 = glp*glpd
      endif

      if(dotp(p(:,3),p(:,5)).lt.megammin.or.
     +   dotp(p(:,4),p(:,5)).lt.megammin) then
         call setreal_ew16_no_IFSR(p,fermion_flav,amp2)
         return
      endif

      if (qq.lt.0d0) then
          gqm = gd(0)
          gqp = gd(1)
      else
          gqm = gu(0)
          gqp = gu(1)
      endif

      gqmd = conjg(gqm)
      gqpd = conjg(gqp)

      gqm2 = gqm*gqmd
      gqp2 = gqp*gqpd

*
      if (fermion_flav(1).lt.0d0) then
          p2 = p(:,1)
          p1 = p(:,2)
      else
          p1 = p(:,1)
          p2 = p(:,2)
      endif
      k1 = p(:,3)
      k2 = p(:,4)
      k  = p(:,5)

      p1k=dotp(p1,k)
      p2k=dotp(p2,k)
      k1k=dotp(k1,k)
      k2k=dotp(k2,k)

      p1k2 = p1k**2
      p2k2 = p2k**2
      k1k2 = k1k**2
      k2k2 = k2k**2

      s =  2d0*dotp(p1,p2)
      t = -2d0*dotp(p1,k1) + ml2
      u = -2d0*dotp(p2,k1) + ml2
      sp = 2d0*dotp(k1,k2) + 2d0*ml2

      s2 = s**2
      t2 = t**2
      u2 = u**2

      dens = 1d0/(s - ph_Zmass2 + ii*ph_ZmZw)
      densd = dconjg(dens)
      dens2 = dens*densd
      densg = 1d0/s

      densp = 1d0/(sp - ph_Zmass2 + ii*ph_ZmZw)
      denspd = dconjg(densp)
      densp2 = densp*denspd
      denspg = 1d0/sp

*
      amp2 =
     -  (-4*densg**2*qq2*(k1k*
     -       (t*(2*p2k*t + s*(2*k1k - 2*p1k + s + t)) + 
     -         (s2 - 2*p1k*t + 4*s*t + 2*t2 - 2*p2k*(s + t) + 
     -            2*k1k*(s + 2*t))*u + (2*p1k + s + 2*t)*u2) - 
     -      4*k2k2*(p2k*(s + t) + p1k*(-4*p2k + s + u)) - 
     -      2*k2k*(4*k1k2*s + t*(-2*p2k2 + 2*p1k*(p2k - s) + s*t) - 
     -         2*(p1k2 - p1k*p2k + p2k*s)*u + s*u2 + 
     -      2*k1k*(-(p1k*s) - p2k*s + 2*p2k*t + s*t + 2*p1k*u + s*u))))/
     -  (k1k*k2k2)
      amp2 = amp2 +
     -  (-2*dens2*(glp2*(gqp2*(4*k2k2*p2k*(2*p1k - s - t) - 
     -            4*k2k*(k1k - p2k)*(k1k*s + p2k*t) - 
     -         4*k2k*(p1k*(k1k + p2k) + (k1k - p2k)*s)*u - 2*k2k*s*u2 + 
     -         k1k*u*(2*p1k*u + (s + t)*(2*k1k - 2*p2k + s + t + u))) + 
     -         gqm2*(4*k2k2*p1k*(2*p2k - s - u) + 
     -          k1k*t*(2*p2k*t + (s + u)*(2*k1k - 2*p1k + s + t + u)) - 
     -            2*k2k*(2*k1k2*s + t*(2*p1k*(p2k - s) + s*t) - 
     -             2*p1k2*u + 2*k1k*((p2k + s)*t + p1k*(-s + u))))) + 
     -      glm2*(gqm2*(4*k2k2*p2k*(2*p1k - s - t) - 
     -            4*k2k*(k1k - p2k)*(k1k*s + p2k*t) - 
     -         4*k2k*(p1k*(k1k + p2k) + (k1k - p2k)*s)*u - 2*k2k*s*u2 + 
     -         k1k*u*(2*p1k*u + (s + t)*(2*k1k - 2*p2k + s + t + u))) + 
     -         gqp2*(4*k2k2*p1k*(2*p2k - s - u) + 
     -         k1k*t*(2*p2k*t + (s + u)*(2*k1k - 2*p1k + s + t + u)) - 
     -            2*k2k*(2*k1k2*s + t*(2*p1k*(p2k - s) + s*t) - 
     -             2*p1k2*u + 2*k1k*((p2k + s)*t + p1k*(-s + u)))))))/
     -  (k1k*k2k2)
      amp2 = amp2 +
     -         (2*densd*densg*qq*(glpd*
     -       (gqpd*(4*k2k2*p2k*(2*p1k - s - t) - 
     -            4*k2k*(k1k - p2k)*(k1k*s + p2k*t) - 
     -         4*k2k*(p1k*(k1k + p2k) + (k1k - p2k)*s)*u - 2*k2k*s*u2 + 
     -         k1k*u*(2*p1k*u + (s + t)*(2*k1k - 2*p2k + s + t + u))) + 
     -         gqmd*(4*k2k2*p1k*(2*p2k - s - u) + 
     -         k1k*t*(2*p2k*t + (s + u)*(2*k1k - 2*p1k + s + t + u)) - 
     -            2*k2k*(2*k1k2*s + t*(2*p1k*(p2k - s) + s*t) - 
     -               2*p1k2*u + 2*k1k*((p2k + s)*t + p1k*(-s + u))))) + 
     -      glmd*(gqmd*(4*k2k2*p2k*(2*p1k - s - t) - 
     -            4*k2k*(k1k - p2k)*(k1k*s + p2k*t) - 
     -         4*k2k*(p1k*(k1k + p2k) + (k1k - p2k)*s)*u - 2*k2k*s*u2 + 
     -         k1k*u*(2*p1k*u + (s + t)*(2*k1k - 2*p2k + s + t + u))) + 
     -         gqpd*(4*k2k2*p1k*(2*p2k - s - u) + 
     -          k1k*t*(2*p2k*t + (s + u)*(2*k1k - 2*p1k + s + t + u)) - 
     -            2*k2k*(2*k1k2*s + t*(2*p1k*(p2k - s) + s*t) - 
     -               2*p1k2*u + 2*k1k*((p2k + s)*t + p1k*(-s + u)))))))/
     -  (k1k*k2k2)
      amp2 = amp2 +
     -         (2*dens*densg*qq*(glp*(gqp*
     -          (4*k2k2*p2k*(2*p1k - s - t) - 
     -            4*k2k*(k1k - p2k)*(k1k*s + p2k*t) - 
     -         4*k2k*(p1k*(k1k + p2k) + (k1k - p2k)*s)*u - 2*k2k*s*u2 + 
     -         k1k*u*(2*p1k*u + (s + t)*(2*k1k - 2*p2k + s + t + u))) + 
     -         gqm*(4*k2k2*p1k*(2*p2k - s - u) + 
     -          k1k*t*(2*p2k*t + (s + u)*(2*k1k - 2*p1k + s + t + u)) - 
     -            2*k2k*(2*k1k2*s + t*(2*p1k*(p2k - s) + s*t) - 
     -             2*p1k2*u + 2*k1k*((p2k + s)*t + p1k*(-s + u))))) + 
     -      glm*(gqm*(4*k2k2*p2k*(2*p1k - s - t) - 
     -            4*k2k*(k1k - p2k)*(k1k*s + p2k*t) - 
     -         4*k2k*(p1k*(k1k + p2k) + (k1k - p2k)*s)*u - 2*k2k*s*u2 + 
     -         k1k*u*(2*p1k*u + (s + t)*(2*k1k - 2*p2k + s + t + u))) + 
     -         gqp*(4*k2k2*p1k*(2*p2k - s - u) + 
     -          k1k*t*(2*p2k*t + (s + u)*(2*k1k - 2*p1k + s + t + u)) - 
     -            2*k2k*(2*k1k2*s + t*(2*p1k*(p2k - s) + s*t) - 
     -             2*p1k2*u + 2*k1k*((p2k + s)*t + p1k*(-s + u)))))))/
     -  (k1k*k2k2)
      amp2 = amp2 +
     -        (-8*denspg**2*qq**4*(t*(2*p2k2 + s2 + 2*p2k*(-s + t)) + 
     -      (2*p2k2 - 2*p2k*(s + t) + s*(s + 2*t))*u + 2*p1k2*(t + u) - 
     -      2*p1k*((t - u)*u + s*(t + u)) + 
     -      2*k1k*(2*p1k2 + 2*p2k2 - 2*p1k*(s + t) - 2*p2k*(s + u) + 
     -         s*(s + t + u))))/(p1k*p2k) +
     -         (-4*densp2*qq2*(glp2*
     -       (gqp2*((2*p1k - s - t)*(2*k1k*p1k - k1k*s - p2k*t) + 
     -            (2*p1k2 - 2*k1k*p2k + 2*p1k*p2k + 2*p2k2 + k1k*s - 
     -               3*p1k*s - 2*p2k*s + s2 - (p1k + p2k - s)*t)*u + 
     -            p1k*u2) + gqm2*
     -          (2*p1k2*t + p1k*
     -             (-2*s*t + 2*p2k*(t - u) + s*u - t*u + u2) + 
     -            t*(2*p2k2 + p2k*(-3*s + t - u) + s*(s + u)) + 
     -         k1k*(4*p2k2 - 2*p1k*t - 2*p2k*(2*s + u) + s*(s + t + u)))
     -     ) + glm2*(gqm2*((2*p1k - s - t)*(2*k1k*p1k - k1k*s - p2k*t) + 
     -            (2*p1k2 - 2*k1k*p2k + 2*p1k*p2k + 2*p2k2 + k1k*s - 
     -               3*p1k*s - 2*p2k*s + s2 - (p1k + p2k - s)*t)*u + 
     -            p1k*u2) + gqp2*
     -          (2*p1k2*t + p1k*
     -             (-2*s*t + 2*p2k*(t - u) + s*u - t*u + u2) + 
     -            t*(2*p2k2 + p2k*(-3*s + t - u) + s*(s + u)) + 
     -         k1k*(4*p2k2 - 2*p1k*t - 2*p2k*(2*s + u) + s*(s + t + u)))
     -         )))/(p1k*p2k)
      amp2 = amp2 +
     -         (4*denspd*denspg*qq**3*
     -    (glpd*(gqpd*((2*p1k - s - t)*(2*k1k*p1k - k1k*s - p2k*t) + 
     -            (2*p1k2 - 2*k1k*p2k + 2*p1k*p2k + 2*p2k2 + k1k*s - 
     -               3*p1k*s - 2*p2k*s + s2 - (p1k + p2k - s)*t)*u + 
     -            p1k*u2) + gqmd*
     -          (2*p1k2*t + p1k*
     -             (-2*s*t + 2*p2k*(t - u) + s*u - t*u + u2) + 
     -            t*(2*p2k2 + p2k*(-3*s + t - u) + s*(s + u)) + 
     -         k1k*(4*p2k2 - 2*p1k*t - 2*p2k*(2*s + u) + s*(s + t + u)))
     -     ) + glmd*(gqmd*((2*p1k - s - t)*(2*k1k*p1k - k1k*s - p2k*t) + 
     -            (2*p1k2 - 2*k1k*p2k + 2*p1k*p2k + 2*p2k2 + k1k*s - 
     -               3*p1k*s - 2*p2k*s + s2 - (p1k + p2k - s)*t)*u + 
     -            p1k*u2) + gqpd*
     -          (2*p1k2*t + p1k*
     -             (-2*s*t + 2*p2k*(t - u) + s*u - t*u + u2) + 
     -            t*(2*p2k2 + p2k*(-3*s + t - u) + s*(s + u)) + 
     -         k1k*(4*p2k2 - 2*p1k*t - 2*p2k*(2*s + u) + s*(s + t + u)))
     -         )))/(p1k*p2k)
      amp2 = amp2 +
     -         (4*densp*denspg*qq**3*(glp*
     -       (gqp*((2*p1k - s - t)*(2*k1k*p1k - k1k*s - p2k*t) + 
     -            (2*p1k2 - 2*k1k*p2k + 2*p1k*p2k + 2*p2k2 + k1k*s - 
     -               3*p1k*s - 2*p2k*s + s2 - (p1k + p2k - s)*t)*u + 
     -            p1k*u2) + gqm*
     -          (2*p1k2*t + p1k*
     -             (-2*s*t + 2*p2k*(t - u) + s*u - t*u + u2) + 
     -            t*(2*p2k2 + p2k*(-3*s + t - u) + s*(s + u)) + 
     -         k1k*(4*p2k2 - 2*p1k*t - 2*p2k*(2*s + u) + s*(s + t + u)))
     -       ) + glm*(gqm*((2*p1k - s - t)*(2*k1k*p1k - k1k*s - p2k*t) + 
     -            (2*p1k2 - 2*k1k*p2k + 2*p1k*p2k + 2*p2k2 + k1k*s - 
     -               3*p1k*s - 2*p2k*s + s2 - (p1k + p2k - s)*t)*u + 
     -            p1k*u2) + gqp*
     -          (2*p1k2*t + p1k*
     -             (-2*s*t + 2*p2k*(t - u) + s*u - t*u + u2) + 
     -            t*(2*p2k2 + p2k*(-3*s + t - u) + s*(s + u)) + 
     -         k1k*(4*p2k2 - 2*p1k*t - 2*p2k*(2*s + u) + s*(s + t + u)))
     -         )))/(p1k*p2k)
      amp2 = amp2 +
     -         (2*ml4*(-(dens2*p1k*p2k*
     -         (2*(glmd*glp + glm*glpd)*(gqm2 + gqp2)*(k1k2 + k2k2)*s + 
     -           glp2*(gqp2*(2*k1k**3 + 
     -                 2*k2k2*(-2*p1k - 2*p2k + s + t + u) + 
     -                 2*k1k*k2k*(-2*p1k - 2*p2k + s + 2*(t + u)) + 
     -                 k1k2*(2*p1k - 2*p2k + 5*(s + t + u))) + 
     -           gqm2*(2*k1k**3 + 2*k2k2*(-2*p1k - 2*p2k + s + t + u) + 
     -                 2*k1k*k2k*(-2*p1k - 2*p2k + s + 2*(t + u)) + 
     -                 k1k2*(-2*p1k + 2*p2k + 5*(s + t + u)))) + 
     -           glm2*(gqm2*(2*k1k**3 + 
     -                 2*k2k2*(-2*p1k - 2*p2k + s + t + u) + 
     -                 2*k1k*k2k*(-2*p1k - 2*p2k + s + 2*(t + u)) + 
     -                 k1k2*(2*p1k - 2*p2k + 5*(s + t + u))) + 
     -           gqp2*(2*k1k**3 + 2*k2k2*(-2*p1k - 2*p2k + s + t + u) + 
     -                 2*k1k*k2k*(-2*p1k - 2*p2k + s + 2*(t + u)) + 
     -                 k1k2*(-2*p1k + 2*p2k + 5*(s + t + u)))))) + 
     -      qq*(densd*(densg*p1k*p2k*
     -             (glpd*(gqpd*
     -                   (2*k1k**3 + 
     -                     2*k2k2*(-2*p1k - 2*p2k + 2*s + t + u) + 
     -                     2*k1k*k2k*(-2*p1k - 2*p2k + s + 2*(t + u)) + 
     -                     k1k2*(2*p1k - 2*p2k + 7*s + 5*(t + u))) + 
     -                  gqmd*(2*k1k**3 + 
     -                     2*k2k2*(-2*p1k - 2*p2k + 2*s + t + u) + 
     -                     2*k1k*k2k*(-2*p1k - 2*p2k + s + 2*(t + u)) + 
     -                     k1k2*(-2*p1k + 2*p2k + 7*s + 5*(t + u)))) + 
     -               glmd*(gqmd*
     -                   (2*k1k**3 + 
     -                     2*k2k2*(-2*p1k - 2*p2k + 2*s + t + u) + 
     -                     2*k1k*k2k*(-2*p1k - 2*p2k + s + 2*(t + u)) + 
     -                     k1k2*(2*p1k - 2*p2k + 7*s + 5*(t + u))) + 
     -                  gqpd*(2*k1k**3 + 
     -                     2*k2k2*(-2*p1k - 2*p2k + 2*s + t + u) + 
     -                     2*k1k*k2k*(-2*p1k - 2*p2k + s + 2*(t + u)) + 
     -                     k1k2*(-2*p1k + 2*p2k + 7*s + 5*(t + u))))) + 
     -            densp*k1k*k2k*
     -             (-((glmd*glp + glm*glpd)*(gqm2 + gqp2)*(k1k + k2k)*
     -                  (p1k - p2k)*(p1k + p2k - s)) + 
     -               glp2*(gqp2*
     -                   (2*k1k2*(p1k - p2k) + 
     -                     k1k*
     -                      (2*k2k*(p1k - p2k) + 
     -                        p2k*(2*p2k - 2*(s + t) - u) + 
     -                        p1k*(2*p2k + t + 2*u)) + 
     -                     k2k*
     -                      (-2*p1k2 + 2*p2k2 - p2k*(s + 2*t + u) + 
     -                        p1k*(s + t + 2*u))) + 
     -                  gqm2*(2*k1k2*(p1k - p2k) + 
     -                     k2k*
     -                      (-2*p1k2 + 2*p2k2 - p2k*(s + 2*t + u) + 
     -                        p1k*(s + t + 2*u)) + 
     -                     k1k*
     -                   (-2*p1k2 + 2*k2k*(p1k - p2k) - p2k*(2*t + u) + 
     -                        p1k*(-2*p2k + 2*s + t + 2*u)))) + 
     -               glm2*(gqm2*
     -                   (2*k1k2*(p1k - p2k) + 
     -                     k1k*
     -                      (2*k2k*(p1k - p2k) + 
     -                        p2k*(2*p2k - 2*(s + t) - u) + 
     -                        p1k*(2*p2k + t + 2*u)) + 
     -                     k2k*
     -                      (-2*p1k2 + 2*p2k2 - p2k*(s + 2*t + u) + 
     -                        p1k*(s + t + 2*u))) + 
     -                  gqp2*(2*k1k2*(p1k - p2k) + 
     -                     k2k*
     -                      (-2*p1k2 + 2*p2k2 - p2k*(s + 2*t + u) + 
     -                        p1k*(s + t + 2*u)) + 
     -                     k1k*
     -                   (-2*p1k2 + 2*k2k*(p1k - p2k) - p2k*(2*t + u) + 
     -                        p1k*(-2*p2k + 2*s + t + 2*u)))))) + 
     -         dens*(densg*p1k*p2k*
     -             (glp*(gqp*(2*k1k**3 + 
     -                     2*k2k2*(-2*p1k - 2*p2k + 2*s + t + u) + 
     -                     2*k1k*k2k*(-2*p1k - 2*p2k + s + 2*(t + u)) + 
     -                     k1k2*(2*p1k - 2*p2k + 7*s + 5*(t + u))) + 
     -                  gqm*(2*k1k**3 + 
     -                     2*k2k2*(-2*p1k - 2*p2k + 2*s + t + u) + 
     -                     2*k1k*k2k*(-2*p1k - 2*p2k + s + 2*(t + u)) + 
     -                     k1k2*(-2*p1k + 2*p2k + 7*s + 5*(t + u)))) + 
     -               glm*(gqm*(2*k1k**3 + 
     -                     2*k2k2*(-2*p1k - 2*p2k + 2*s + t + u) + 
     -                     2*k1k*k2k*(-2*p1k - 2*p2k + s + 2*(t + u)) + 
     -                     k1k2*(2*p1k - 2*p2k + 7*s + 5*(t + u))) + 
     -                  gqp*(2*k1k**3 + 
     -                     2*k2k2*(-2*p1k - 2*p2k + 2*s + t + u) + 
     -                     2*k1k*k2k*(-2*p1k - 2*p2k + s + 2*(t + u)) + 
     -                     k1k2*(-2*p1k + 2*p2k + 7*s + 5*(t + u)))))) - 
     -         qq*(-2*k1k2*k2k2*
     -             (-(densp2*(glm2 + glp2)*(gqm2 + gqp2)) + 
     -               denspg*qq*
     -                (densp*(glm + glp)*(gqm + gqp) + 
     -              denspd*(glmd + glpd)*(gqmd + gqpd) - 4*denspg*qq))*s
     -             + 4*densg**2*p1k*p2k*
     -             (2*k1k**3 + 2*k2k2*(-2*p1k - 2*p2k + 2*s + t + u) +
     -               2*k1k*k2k*(-2*p1k - 2*p2k + s + 2*(t + u)) + 
     -               k1k2*(7*s + 5*(t + u)))))))/(k1k2*k2k2*p1k*p2k)
      amp2 = amp2 +
     -     (8*densg**2*ml2*qq2*(2*k1k**3*(2*s + t + u) - 
     -      2*k1k*k2k*(-p1k2 + 2*p1k*p2k - p2k2 - p1k*s - p2k*s + 
     -      k2k*(p1k + p2k + s) + 2*p2k*t + s*t + (2*p1k + s - 2*t)*u) + 
     -      k2k2*(8*p1k*p2k - 2*p1k*s - 2*p2k*s - 4*p2k*t + s*t + 
     -         (-4*p1k + s + 2*t)*u) + 
     -      k1k2*(-3*p1k*s - 3*p2k*s + s2 - 4*k2k*(p1k + p2k + 2*s) - 
     -       p1k*t + p2k*t + 4*s*t + t2 + (p1k - p2k + 4*s + 6*t)*u + 
     -         u2)))/(k1k2*k2k2) +
     -       (2*dens2*ml2*(-2*(glmd*glp + glm*glpd)*(gqm2 + gqp2)*k1k*
     -       (k2k2*s + k1k*(-k1k + p1k + p2k)*s + 
     -         k2k*(p1k*(4*p2k - s) + s*(2*k1k - p2k + t + u))) + 
     -      glm2*(gqp2*(2*k2k2*(2*p1k - t)*(2*p2k - s - u) + 
     -            2*k1k**3*(s + t + u) + 
     -            4*k1k*k2k*(-(k2k*p1k) + p1k2 + p1k*(p2k - u) + 
     -               t*(-p2k + u)) + 
     -            k1k2*(s2 - 4*k2k*(p1k + p2k + s) + 4*p2k*t + 6*s*t + 
     -               t2 + 2*s*u + 6*t*u + u2 - 2*p1k*(s + t + u))) + 
     -         gqm2*(2*k2k2*(2*p1k - s - t)*(2*p2k - u) + 
     -            2*k1k**3*(s + t + u) + 
     -            4*k1k*k2k*(-(k2k*p2k) + p2k*(p1k + p2k - t) + 
     -               (-p1k + t)*u) + 
     -            k1k2*(-4*k2k*(p1k + p2k + s) + (s + t)**2 + 4*p1k*u + 
     -               6*(s + t)*u + u2 - 2*p2k*(s + t + u)))) + 
     -      glp2*(gqm2*(2*k2k2*(2*p1k - t)*(2*p2k - s - u) + 
     -            2*k1k**3*(s + t + u) + 
     -            4*k1k*k2k*(-(k2k*p1k) + p1k2 + p1k*(p2k - u) + 
     -               t*(-p2k + u)) + 
     -            k1k2*(s2 - 4*k2k*(p1k + p2k + s) + 4*p2k*t + 6*s*t + 
     -               t2 + 2*s*u + 6*t*u + u2 - 2*p1k*(s + t + u))) + 
     -         gqp2*(2*k2k2*(2*p1k - s - t)*(2*p2k - u) + 
     -            2*k1k**3*(s + t + u) + 
     -            4*k1k*k2k*(-(k2k*p2k) + p2k*(p1k + p2k - t) + 
     -               (-p1k + t)*u) + 
     -          k1k2*(-4*k2k*(p1k + p2k + s) + (s + t)**2 + 4*p1k*u + 
     -               6*(s + t)*u + u2 - 2*p2k*(s + t + u))))))/
     -  (k1k2*k2k2) +
     -         (-2*densd*densg*ml2*qq*
     -    (glmd*(gqpd*(2*k2k2*(2*p1k - t)*(2*p2k - s - u) + 
     -            2*k1k**3*(2*s + t + u) - 
     -            2*k1k*k2k*(-2*p1k2 + 2*p1k*p2k - p1k*s - p2k*s + 
     -            k2k*(2*p1k + s) + 2*p2k*t + s*t + (2*p1k + s - 2*t)*u)
     -             + k1k2*(-2*p2k*s + s2 - 4*k2k*(p1k + p2k + 2*s) +
     -               4*p2k*t + 6*s*t + t2 + 2*s*u + 6*t*u + u2 - 
     -               2*p1k*(2*s + t + u))) + 
     -         gqmd*(2*k2k2*(2*p1k - s - t)*(2*p2k - u) + 
     -            2*k1k**3*(2*s + t + u) + 
     -            k1k2*(-2*p1k*s - 4*p2k*s + s2 - 
     -               4*k2k*(p1k + p2k + 2*s) - 2*p2k*t + 2*s*t + t2 + 
     -               4*p1k*u - 2*p2k*u + 6*s*u + 6*t*u + u2) - 
     -            2*k1k*k2k*(k2k*(2*p2k + s) - (2*p2k + s)*(p2k - t) + 
     -               (s - 2*t)*u + p1k*(2*p2k - s + 2*u)))) + 
     -      glpd*(gqmd*(2*k2k2*(2*p1k - t)*(2*p2k - s - u) + 
     -            2*k1k**3*(2*s + t + u) - 
     -            2*k1k*k2k*(-2*p1k2 + 2*p1k*p2k - p1k*s - p2k*s + 
     -            k2k*(2*p1k + s) + 2*p2k*t + s*t + (2*p1k + s - 2*t)*u)
     -             + k1k2*(-2*p2k*s + s2 - 4*k2k*(p1k + p2k + 2*s) + 
     -               4*p2k*t + 6*s*t + t2 + 2*s*u + 6*t*u + u2 - 
     -               2*p1k*(2*s + t + u))) + 
     -         gqpd*(2*k2k2*(2*p1k - s - t)*(2*p2k - u) + 
     -            2*k1k**3*(2*s + t + u) + 
     -            k1k2*(-2*p1k*s - 4*p2k*s + s2 - 
     -               4*k2k*(p1k + p2k + 2*s) - 2*p2k*t + 2*s*t + t2 + 
     -               4*p1k*u - 2*p2k*u + 6*s*u + 6*t*u + u2) - 
     -            2*k1k*k2k*(k2k*(2*p2k + s) - (2*p2k + s)*(p2k - t) + 
     -             (s - 2*t)*u + p1k*(2*p2k - s + 2*u))))))/(k1k2*k2k2)
      amp2 = amp2 +
     -        (-2*dens*densg*ml2*qq*(glm*
     -       (gqp*(2*k2k2*(2*p1k - t)*(2*p2k - s - u) + 
     -            2*k1k**3*(2*s + t + u) - 
     -            2*k1k*k2k*(-2*p1k2 + 2*p1k*p2k - p1k*s - p2k*s + 
     -            k2k*(2*p1k + s) + 2*p2k*t + s*t + (2*p1k + s - 2*t)*u)
     -             + k1k2*(-2*p2k*s + s2 - 4*k2k*(p1k + p2k + 2*s) +
     -               4*p2k*t + 6*s*t + t2 + 2*s*u + 6*t*u + u2 - 
     -               2*p1k*(2*s + t + u))) + 
     -         gqm*(2*k2k2*(2*p1k - s - t)*(2*p2k - u) + 
     -            2*k1k**3*(2*s + t + u) + 
     -            k1k2*(-2*p1k*s - 4*p2k*s + s2 - 
     -               4*k2k*(p1k + p2k + 2*s) - 2*p2k*t + 2*s*t + t2 + 
     -               4*p1k*u - 2*p2k*u + 6*s*u + 6*t*u + u2) - 
     -            2*k1k*k2k*(k2k*(2*p2k + s) - (2*p2k + s)*(p2k - t) + 
     -               (s - 2*t)*u + p1k*(2*p2k - s + 2*u)))) + 
     -      glp*(gqm*(2*k2k2*(2*p1k - t)*(2*p2k - s - u) + 
     -            2*k1k**3*(2*s + t + u) - 
     -            2*k1k*k2k*(-2*p1k2 + 2*p1k*p2k - p1k*s - p2k*s + 
     -            k2k*(2*p1k + s) + 2*p2k*t + s*t + (2*p1k + s - 2*t)*u)
     -             + k1k2*(-2*p2k*s + s2 - 4*k2k*(p1k + p2k + 2*s) +
     -               4*p2k*t + 6*s*t + t2 + 2*s*u + 6*t*u + u2 - 
     -               2*p1k*(2*s + t + u))) + 
     -         gqp*(2*k2k2*(2*p1k - s - t)*(2*p2k - u) + 
     -            2*k1k**3*(2*s + t + u) + 
     -            k1k2*(-2*p1k*s - 4*p2k*s + s2 - 
     -               4*k2k*(p1k + p2k + 2*s) - 2*p2k*t + 2*s*t + t2 + 
     -               4*p1k*u - 2*p2k*u + 6*s*u + 6*t*u + u2) - 
     -            2*k1k*k2k*(k2k*(2*p2k + s) - (2*p2k + s)*(p2k - t) + 
     -            (s - 2*t)*u + p1k*(2*p2k - s + 2*u))))))/(k1k2*k2k2)
      amp2 = amp2 +
     -        (16*denspg**2*ml2*qq**4*
     -    (4*p1k2 + 4*p2k2 - 2*k1k*(p1k + p2k - s) - 4*p1k*s - 4*p2k*s + 
     -      2*s2 - p1k*t + p2k*t + s*t + (p1k - p2k + s)*u))/(p1k*p2k)+
     -         (4*densp2*ml2*qq2*((glmd*glp + glm*glpd)*(gqm2 + gqp2)*
     -       (2*(p1k2 + p2k2) - 2*(p1k + p2k)*s + s2) + 
     -      glm2*(gqp2*(2*p1k2 + 2*p2k2 - 2*k1k*(p1k + p2k - s) - 
     -            p1k*s - 3*p2k*s + s2 - p1k*t + p2k*t + s*t + 
     -            (p1k - p2k + s)*u) + 
     -         gqm2*(2*p1k2 + 2*p2k2 - 2*k1k*(p1k + p2k - s) - 3*p1k*s - 
     -          p2k*s + s2 - p1k*t + p2k*t + s*t + (p1k - p2k + s)*u)) + 
     -      glp2*(gqm2*(2*p1k2 + 2*p2k2 - 2*k1k*(p1k + p2k - s) - 
     -            p1k*s - 3*p2k*s + s2 - p1k*t + p2k*t + s*t + 
     -            (p1k - p2k + s)*u) + 
     -         gqp2*(2*p1k2 + 2*p2k2 - 2*k1k*(p1k + p2k - s) - 3*p1k*s - 
     -         p2k*s + s2 - p1k*t + p2k*t + s*t + (p1k - p2k + s)*u))))/
     -     (p1k*p2k)
      amp2 = amp2 +
     -         (-4*denspd*denspg*ml2*qq**3*
     -    (glmd*(gqpd*(4*p1k2 + 4*p2k2 - 2*k1k*(p1k + p2k - s) - 
     -            3*p1k*s - 5*p2k*s + 2*s2 - p1k*t + p2k*t + s*t + 
     -            (p1k - p2k + s)*u) + 
     -       gqmd*(4*p1k2 + 4*p2k2 - 2*k1k*(p1k + p2k - s) - 5*p1k*s - 
     -       3*p2k*s + 2*s2 - p1k*t + p2k*t + s*t + (p1k - p2k + s)*u)
     -     ) + glpd*(gqmd*(4*p1k2 + 4*p2k2 - 2*k1k*(p1k + p2k - s) - 
     -            3*p1k*s - 5*p2k*s + 2*s2 - p1k*t + p2k*t + s*t + 
     -            (p1k - p2k + s)*u) + 
     -     gqpd*(4*p1k2 + 4*p2k2 - 2*k1k*(p1k + p2k - s) - 5*p1k*s - 
     -       3*p2k*s + 2*s2 - p1k*t + p2k*t + s*t + (p1k - p2k + s)*u)
     -         )))/(p1k*p2k)
      amp2 = amp2 +
     -   (-4*densp*denspg*ml2*qq**3*
     -  (glm*(gqp*(4*p1k2 + 4*p2k2 - 2*k1k*(p1k + p2k - s) - 3*p1k*s - 
     -       5*p2k*s + 2*s2 - p1k*t + p2k*t + s*t + (p1k - p2k + s)*u)
     -           + gqm*(4*p1k2 + 4*p2k2 - 2*k1k*(p1k + p2k - s) - 
     -            5*p1k*s - 3*p2k*s + 2*s2 - p1k*t + p2k*t + s*t + 
     -            (p1k - p2k + s)*u)) + 
     -      glp*(gqm*(4*p1k2 + 4*p2k2 - 2*k1k*(p1k + p2k - s) - 
     -            3*p1k*s - 5*p2k*s + 2*s2 - p1k*t + p2k*t + s*t + 
     -            (p1k - p2k + s)*u) + 
     -     gqp*(4*p1k2 + 4*p2k2 - 2*k1k*(p1k + p2k - s) - 5*p1k*s - 
     -       3*p2k*s + 2*s2 - p1k*t + p2k*t + s*t + (p1k - p2k + s)*u)
     -         )))/(p1k*p2k)+
     -       (2*ml2*ml4*(2*dens2*(glm2 + glp2)*(gqm2 + gqp2)*
     -       (2*k1k2 + 2*k1k*k2k + k2k2)*p1k*p2k - 
     -     qq*(-(densg*qq*(8*densg*(2*k1k2 + 2*k1k*k2k + k2k2)*p1k*p2k)
     +     +     dens*((glm + glp)*(gqm + gqp)*
     -             (2*densg*(2*k1k2 + 2*k1k*k2k + k2k2)*p1k*p2k)) + 
     -     densd*((glmd + glpd)*(gqmd + gqpd)*
     -             (2*densg*(2*k1k2 + 2*k1k*k2k + k2k2)*p1k*p2k)))))/
     -  (k1k2*k2k2*p1k*p2k) )/(k1k*k2k*p1k*p2k)
c.....mauro-pair b
      running_el2=dcmplx(em_alpha)*4.d0*pi
c.....mauro-pair e      
      
      amp2 = dble( amp2 * el2_scheme*dconjg(el2_scheme) * running_el2 
     +             /4/3/(st_alpha/(2*pi)) )
*
      end
*
**
*
      complex*16 function e_(q1,q2,q3,q4)
      implicit none
      real*8 q1(0:3),q2(0:3),q3(0:3),q4(0:3)

      complex*16 esign

      esign = -(0.d0,1.d0)

      e_ =q1(1)*q2(2)*q3(3)*q4(0)-q1(1)*q2(2)*q3(0)*q4(3)+
     .    q1(1)*q2(3)*q3(0)*q4(2)-q1(1)*q2(3)*q3(2)*q4(0)+
     .    q1(1)*q2(0)*q3(2)*q4(3)-q1(1)*q2(0)*q3(3)*q4(2)+
     .    q1(2)*q2(1)*q3(0)*q4(3)-q1(2)*q2(1)*q3(3)*q4(0)+
     .    q1(2)*q2(3)*q3(1)*q4(0)-q1(2)*q2(3)*q3(0)*q4(1)+
     .    q1(2)*q2(0)*q3(3)*q4(1)-q1(2)*q2(0)*q3(1)*q4(3)+
     .    q1(3)*q2(1)*q3(2)*q4(0)-q1(3)*q2(1)*q3(0)*q4(2)+
     .    q1(3)*q2(2)*q3(0)*q4(1)-q1(3)*q2(2)*q3(1)*q4(0)+
     .    q1(3)*q2(0)*q3(1)*q4(2)-q1(3)*q2(0)*q3(2)*q4(1)+
     .    q1(0)*q2(1)*q3(3)*q4(2)-q1(0)*q2(1)*q3(2)*q4(3)+
     .    q1(0)*q2(2)*q3(1)*q4(3)-q1(0)*q2(2)*q3(3)*q4(1)+
     .    q1(0)*q2(3)*q3(2)*q4(1)-q1(0)*q2(3)*q3(1)*q4(2)

      e_ = esign * e_ 

      return
      end function e_
