! =============================================================================================
!
! This file is part of FastSpec, a fast stellar spectrum synthesis code developed by
! Oleg Kochukhov (Uppsala University), oleg.kochukhov@physics.uu.se
!
! solver.f90: radiative transfer solvers - a scalar DELO-Bezier formal solver for the
! emergent intensity in the non-magnetic case and a Stokes-vector DELO solver with the
! full 4x4 propagation matrix for polarised radiative transfer, both for plane-parallel and
! spherical model atmospheres (ray geometry from SphereInit) and with an optional isothermal
! slab above the top layer; the mean intensity of coherent continuum scattering (ScatJ:
! Hermitian block Feautrier for plane-parallel models, variable Eddington factors for
! spherical ones); auxiliary optical depth and derivative routines.
!
! =============================================================================================

! Radiative transfer formal solvers and auxiliary subroutines
MODULE Solver

  USE Config
  USE AtmosData
  USE SpecData
  USE Utils

  IMPLICIT NONE

  ! 4x4 identity matrix used by the polarised DELO solver
  REAL(8), PARAMETER, PRIVATE :: Ident(4, 4) = RESHAPE( &
    [1d0,0d0,0d0,0d0, 0d0,1d0,0d0,0d0, 0d0,0d0,1d0,0d0, 0d0,0d0,0d0,1d0], [4, 4])

  PRIVATE :: SlabStokes, ExpNeg, HermiteCoef

  ! Spherical continuum scattering: rays precomputed by ScatRayInit (one tangent ray per layer
  ! below the top, then the core rays)
  INTEGER :: NscRay = 0
  INTEGER, ALLOCATABLE :: ScN(:)         ! number of layers crossed by each ray
  LOGICAL, ALLOCATABLE :: ScCore(:)      ! core ray reaching the deepest layer
  REAL(8), ALLOCATABLE :: ScM(:,:)       ! column mass along the ray
  REAL(8), ALLOCATABLE :: ScMu(:,:)      ! local mu of the ray at each layer
  REAL(8), ALLOCATABLE :: ScW(:,:)       ! quadrature weight of the ray at each layer

  ! Spherical ray geometry, precomputed once by SphereInit. Each mu angle (defined at the
  ! outermost model layer) corresponds to a ray with impact parameter p = Rtop*sqrt(1-mu^2).
  ! Rays that miss the deepest layer (grazing) pass through the atmosphere twice; their
  ! points beyond the tangent point revisit the same layers in reverse order.
  INTEGER, ALLOCATABLE :: NtauMu(:)      ! number of points along each ray
  INTEGER, ALLOCATABLE :: MapMu(:,:)     ! ray point -> atmosphere layer index
  REAL(8), ALLOCATABLE :: RhoxMu(:,:)    ! column mass along the ray
  REAL(8), ALLOCATABLE :: MuLoc(:,:)     ! cosine of ray-to-local-radial angle (signed)
  LOGICAL, ALLOCATABLE :: GrazMu(:)      ! ray misses the deepest layer

  CONTAINS

  ! Precompute the ray geometry for spherical radiative transfer:
  ! the column-mass steps of the model are scaled by the ratio of the geometrical path along
  ! the ray to the radial path, dm_ray = dm_rad * (r_k + r_k-1) / (z_k + z_k-1), where
  ! z = sqrt(r^2 - p^2) is the distance along the ray from the plane through the stellar
  ! center perpendicular to the line of sight
  SUBROUTINE SphereInit

    INTEGER :: im, k, kt, n
    REAL(8) :: P, Zk, Zk1, Chord, Rk(Ntau)

    ! layer radii
    Rk = Radius + Atmos%Height

    ALLOCATE(NtauMu(Nmu), GrazMu(Nmu), MapMu(2*Ntau, Nmu), &
             RhoxMu(2*Ntau, Nmu), MuLoc(2*Ntau, Nmu))
    MapMu = 0
    RhoxMu = 0d0
    MuLoc = 0d0

    ! loop over the rays
    DO im = 1, Nmu

      ! limb rays with mu = 0 are tangent to the surface and carry no information
      IF (Xmu(im) <= 0d0) CALL ErrStop('SphereInit: mu = 0 rays are unsupported for spherical models')

      ! impact parameter of this ray
      P = Rk(1) * SQRT((1d0 - Xmu(im)) * (1d0 + Xmu(im)))
      GrazMu(im) = P > Rk(Ntau)

      ! deepest layer reached by the ray: all layers for normal rays, the layer above the
      ! tangent point for grazing rays
      n = Ntau
      IF (GrazMu(im)) THEN
        DO kt = 2, Ntau
          IF (P >= Rk(kt)) EXIT
        END DO
        n = kt - 1
        IF (n < 2) CALL ErrStop('SphereInit: grazing ray tangent in the top model layer; ' // &
                                'use DISKQUAD=0 or remove mu values close to 0')
      END IF

      ! column mass and local mu from the surface down to the deepest layer reached;
      ! z is computed in the factored form to avoid cancellation near the tangent point
      RhoxMu(1, im) = Atmos(1)%Rhox / Xmu(im)
      Zk1 = SQRT((Rk(1) - P) * (Rk(1) + P))
      MuLoc(1, im) = Zk1 / Rk(1)
      MapMu(1, im) = 1
      DO k = 2, n
        Zk = SQRT((Rk(k) - P) * (Rk(k) + P))
        RhoxMu(k, im) = RhoxMu(k-1, im) + (Atmos(k)%Rhox - Atmos(k-1)%Rhox) * &
                        (Rk(k) + Rk(k-1)) / (Zk + Zk1)
        MuLoc(k, im) = Zk / Rk(k)
        MapMu(k, im) = k
        Zk1 = Zk
      END DO

      ! normal rays terminate at the deepest layer
      IF (.NOT. GrazMu(im)) THEN
        NtauMu(im) = Ntau
        CYCLE
      END IF

      ! grazing rays: column mass across the tangent shell is the geometrical chord times
      ! the local mass density gradient dm/dr
      Chord = 2d0 * SQRT((Rk(n) - P) * (Rk(n) + P))
      RhoxMu(n+1, im) = RhoxMu(n, im) + Chord * (Atmos(n+1)%Rhox - Atmos(n)%Rhox) / (Rk(n) - Rk(n+1))

      ! the far half of the ray revisits the crossed layers in reverse order with the
      ! mirrored column-mass increments and the opposite sign of the local mu
      MapMu(n+1, im) = n
      MuLoc(n+1, im) = -MuLoc(n, im)
      DO k = n + 2, 2 * n
        RhoxMu(k, im) = RhoxMu(k-1, im) + (RhoxMu(2*n-k+2, im) - RhoxMu(2*n-k+1, im))
        MapMu(k, im) = 2 * n + 1 - k
        MuLoc(k, im) = -MuLoc(2*n+1-k, im)
      END DO
      NtauMu(im) = 2 * n

    END DO

  END SUBROUTINE SphereInit

  ! Emergent intensity for one wavelength via the scalar DELO-Bezier solver (plane-parallel models)
  SUBROUTINE LocPrfPP(Ploc, Xmu, Nmu, Xki, Src, Rhox, Ntau)

    INTEGER, INTENT(IN) :: Nmu, Ntau
    REAL(8), INTENT(IN) :: Xmu(Nmu), Xki(Ntau), Src(Ntau), Rhox(Ntau)
    REAL(8), INTENT(OUT) :: Ploc(Nmu)
    INTEGER :: im, k, k1
    REAL(8) :: Srd(Ntau), Deltau(Ntau), U(Ntau), Dtau, Dtau2, Idtau2, &
               Eps, Alpha, Beta, Gamma, Y, Imu

    ! steps in the monochromatic optical depth scale and source function derivative at mu = 1
    CALL TauStep(Rhox, Xki, 1d0, Ntau, Deltau)
    CALL CentDer(Deltau, Src, 1, Ntau, Srd)

    ! Bezier control point term, independent of mu
    DO k = 1, Ntau - 1
      U(k) = 0.5D0 * (Src(k) + 0.5D0 * Deltau(k) * Srd(k) + Src(k+1) - 0.5D0 * Deltau(k) * Srd(k+1))
    END DO

    ! Loop over limb angles
    DO im = 1, Nmu
      Imu = 1D0 / Xmu(im)

      ! boundary condition
      Y = Src(Ntau)

      ! main loop of DELO integrator
      DO k = Ntau - 1, 1, -1
        k1 = k + 1
        Dtau = Deltau(k) * Imu
        Dtau2 = Dtau * Dtau
        Idtau2 = 1.0D0 / Dtau2

        ! terms of the RT-Bezier integral; optimal limit 5d-3
        IF (Dtau < 5D-3) THEN                ! Analytical expansion
          Eps = 1D0 - Dtau + 0.5D0 * Dtau2 - Dtau2 * Dtau / 6D0 + Dtau2 * Dtau2 / 24D0
          Alpha = Dtau / 3D0 - Dtau2 / 12D0 + Dtau2 * Dtau / 60D0
          Beta  = Dtau / 3D0 - Dtau2 * 0.25D0 + Dtau2 * Dtau * 0.1D0
          Gamma = Dtau / 3D0 - Dtau2 / 6D0 + Dtau2 * Dtau * 0.05D0
        ELSE                                 ! Accurate calculation
          IF (Dtau < 100D0) THEN
            Eps = EXP(-Dtau)
          ELSE
            Eps = 0.D0
          END IF
          Alpha = (Dtau2 - 2D0 * Dtau + 2D0 - 2D0 * Eps) * Idtau2
          Beta  = (2D0 - (2D0 + 2D0 * Dtau + Dtau2) * Eps) * Idtau2
          Gamma = (2D0 * Dtau - 4D0 + (2D0 * Dtau + 4D0) * Eps) * Idtau2
        END IF

        ! integration
        Y = Y * Eps + Alpha * Src(k) + Beta * Src(k1) + Gamma * U(k)
      END DO

      ! isothermal slab above the top layer
      IF (TopBoundary > 0d0) Y = Src(1) + (Y - Src(1)) * ExpNeg(TopBoundary * Xki(1) * Rhox(1) * Imu)

      ! spectral intensity at this limb angle
      Ploc(im) = Y
    END DO

  END SUBROUTINE LocPrfPP

  ! Emergent intensity for one wavelength via the scalar DELO-Bezier solver for spherical models
  SUBROUTINE LocPrfSph(Ploc, Xki, Src)

    REAL(8), INTENT(IN) :: Xki(Ntau), Src(Ntau)
    REAL(8), INTENT(OUT) :: Ploc(Nmu)
    INTEGER :: im, k, N
    REAL(8) :: XkiR(2*Ntau), SrcR(2*Ntau), Deltau(2*Ntau), Y, Eslab

    ! Loop over limb angles
    DO im = 1, Nmu

      ! gather opacity and source function along the ray (identity map for normal rays,
      ! mirrored for grazing rays)
      N = NtauMu(im)
      DO k = 1, N
        XkiR(k) = Xki(MapMu(k, im))
        SrcR(k) = Src(MapMu(k, im))
      END DO

      ! optical depth steps on the ray column-mass scale (the geometrical path scaling
      ! is already contained in RhoxMu, so no division by mu)
      CALL TauStep(RhoxMu(1:N, im), XkiR(1:N), 1d0, N, Deltau(1:N))

      ! grazing rays carry no incoming radiation at the far surface; normal rays are
      ! thermalized at the deepest layer
      IF (GrazMu(im)) THEN
        Y = 0d0
      ELSE
        Y = SrcR(N)
      END IF

      ! isothermal slab above the top layer: emission entering grazing rays
      IF (TopBoundary > 0d0) THEN
        Eslab = ExpNeg(TopBoundary * XkiR(1) * RhoxMu(1, im))
        IF (GrazMu(im)) Y = SrcR(1) * (1d0 - Eslab)
      END IF

      Ploc(im) = DeloScalar(Deltau(1:N), SrcR(1:N), N, Y)

      ! isothermal slab above the top layer: emergent ray
      IF (TopBoundary > 0d0) Ploc(im) = SrcR(1) + (Ploc(im) - SrcR(1)) * Eslab

    END DO

  END SUBROUTINE LocPrfSph

  ! DELO-Bezier integration of the emergent intensity along one ray with the given optical
  ! depth steps, source function, and boundary intensity Y0
  FUNCTION DeloScalar(Deltau, Src, N, Y0) RESULT(Y)

    INTEGER, INTENT(IN) :: N
    REAL(8), INTENT(IN) :: Deltau(N), Src(N), Y0
    INTEGER :: k, k1
    REAL(8) :: Srd(N), Dtau, Dtau2, Idtau2, Eps, Alpha, Beta, Gamma, U, Y

    ! derivative of the source function
    CALL CentDer(Deltau, Src, 1, N, Srd)

    ! boundary condition
    Y = Y0

    ! main loop of DELO integrator
    DO k = N - 1, 1, -1
      k1 = k + 1
      Dtau = Deltau(k)
      Dtau2 = Dtau * Dtau
      Idtau2 = 1.0D0 / Dtau2

      ! terms of the RT-Bezier integral; optimal limit 5d-3
      IF (Dtau < 5D-3) THEN                ! Analytical expansion
        Eps = 1D0 - Dtau + 0.5D0 * Dtau2 - Dtau2 * Dtau / 6D0 + Dtau2 * Dtau2 / 24D0
        Alpha = Dtau / 3D0 - Dtau2 / 12D0 + Dtau2 * Dtau / 60D0
        Beta  = Dtau / 3D0 - Dtau2 * 0.25D0 + Dtau2 * Dtau * 0.1D0
        Gamma = Dtau / 3D0 - Dtau2 / 6D0 + Dtau2 * Dtau * 0.05D0
      ELSE                                 ! Accurate calculation
        IF (Dtau < 100D0) THEN
          Eps = EXP(-Dtau)
        ELSE
          Eps = 0.D0
        END IF
        Alpha = (Dtau2 - 2D0 * Dtau + 2D0 - 2D0 * Eps) * Idtau2
        Beta  = (2D0 - (2D0 + 2D0 * Dtau + Dtau2) * Eps) * Idtau2
        Gamma = (2D0 * Dtau - 4D0 + (2D0 * Dtau + 4D0) * Eps) * Idtau2
      END IF

      ! integration
      U = 0.5D0 * (Src(k) + 0.5D0 * Dtau * Srd(k) + Src(k1) - 0.5D0 * Dtau * Srd(k1))
      Y = Y * Eps + Alpha * Src(k) + Beta * Src(k1) + Gamma * U
    END DO

  END FUNCTION DeloScalar

  ! Mean intensity for coherent continuum scattering, S = Qth + Omg J, at one wavelength on the
  ! model depth grid, for plane-parallel or spherical geometry
  SUBROUTINE ScatJ(Xki, Omg, Qth, Bp, J)

    REAL(8), INTENT(IN) :: Xki(Ntau), Omg(Ntau), Qth(Ntau), Bp(Ntau)
    REAL(8), INTENT(OUT) :: J(Ntau)
    REAL(8) :: Rhox(Ntau)

    IF (Radius > 0d0) THEN
      CALL ScatJSph(Xki, Omg, Qth, Bp, J)
    ELSE
      Rhox = Atmos%Rhox
      CALL ScatJPP(Rhox, Xki, Omg, Qth, Bp, Ntau, J)
    END IF

  END SUBROUTINE ScatJ

  ! Mean intensity for coherent continuum scattering, S = Qth + Omg J, from the angle-coupled
  ! block Feautrier system with Hermitian differencing (plane-parallel models)
  SUBROUTINE ScatJPP(Rhox, Xki, Omg, Qth, Bp, Ntau, J)

    INTEGER, INTENT(IN) :: Ntau
    REAL(8), INTENT(IN) :: Rhox(Ntau), Xki(Ntau), Omg(Ntau), Qth(Ntau), Bp(Ntau)
    REAL(8), INTENT(OUT) :: J(Ntau)
    INTEGER :: k, m, l, i
    REAL(8) :: Dt(Ntau), Dk(ScatNmu, ScatNmu, Ntau), Yk(ScatNmu, Ntau)
    REAL(8) :: Mt(ScatNmu, ScatNmu), Rh(ScatNmu, ScatNmu + 1), Mu2(ScatNmu)
    REAL(8) :: U(ScatNmu), Up(ScatNmu), Am(ScatNmu), Cm(ScatNmu), Dg(ScatNmu), Wd(ScatNmu)
    REAL(8) :: Ti(ScatNmu)
    REAL(8) :: H, H1, H2, Ah, Bh, Gh, Al, Ga, Wy, F, S2, Ip

    Mu2 = ScatMu * ScatMu

    ! optical depth steps at mu = 1
    CALL TauStep(Rhox, Xki, 1d0, Ntau, Dt)
    Dt(1:Ntau-1) = MAX(Dt(1:Ntau-1), ScatDtMin)

    ! isothermal slab above the top layer: incident I- = (1 - exp(-T/mu)) S(1)
    Ti = 0d0
    IF (TopBoundary > 0d0) THEN
      DO m = 1, ScatNmu
        Ti(m) = 1d0 - ExpNeg(TopBoundary * Xki(1) * Rhox(1) / ScatMu(m))
      END DO
    END IF

    ! forward elimination over depth
    H = Dt(1)
    DO k = 1, Ntau
      Ah = 0d0
      Bh = 1d0
      Gh = 0d0

      ! top: second-order condition mu du/dtau = u - I-
      IF (k == 1) THEN
        DO m = 1, ScatNmu
          Cm(m) = 2d0 * Mu2(m) / (H * H)
          Dg(m) = 1d0 + 2d0 * ScatMu(m) / H + Cm(m)
          Rh(m, ScatNmu + 1) = Qth(1) * (1d0 + 2d0 * ScatMu(m) / H * Ti(m))
        END DO
        Am = 0d0

      ! bottom: diffusion I+ = B + mu dB/dtau
      ELSE IF (k == Ntau) THEN
        H = Dt(Ntau - 1)
        DO m = 1, ScatNmu
          Am(m) = 2d0 * Mu2(m) / (H * H)
          Dg(m) = 1d0 + 2d0 * ScatMu(m) / H + Am(m)
          Ip = Bp(Ntau) + ScatMu(m) * (Bp(Ntau) - Bp(Ntau - 1)) / H
          Rh(m, ScatNmu + 1) = Qth(Ntau) + 2d0 * ScatMu(m) / H * Ip
        END DO
        Cm = 0d0

      ! interior: Hermitian three-point relation
      ELSE
        H1 = Dt(k - 1)
        H2 = Dt(k)
        CALL HermiteCoef(H1, H2, Ah, Bh, Gh)
        S2 = Ah * Qth(k - 1) + Bh * Qth(k) + Gh * Qth(k + 1)
        DO m = 1, ScatNmu
          Am(m) = 2d0 * Mu2(m) / (H1 * (H1 + H2))
          Cm(m) = 2d0 * Mu2(m) / (H2 * (H1 + H2))
          Dg(m) = Am(m) + Cm(m) + Bh
          Am(m) = Am(m) - Ah
          Cm(m) = Cm(m) - Gh
          Rh(m, ScatNmu + 1) = S2
        END DO
      END IF

      ! diagonal block with the scattering coupling; right-hand side block C
      Ga = Gh * Omg(MIN(k + 1, Ntau))
      DO l = 1, ScatNmu
        DO m = 1, ScatNmu
          Mt(m, l) = -Bh * Omg(k) * ScatWmu(l)
          Rh(m, l) = Ga * ScatWmu(l)
        END DO
        Mt(l, l) = Mt(l, l) + Dg(l)
        Rh(l, l) = Rh(l, l) + Cm(l)
      END DO

      ! slab radiation scattered at the top
      IF (k == 1 .AND. TopBoundary > 0d0) THEN
        DO l = 1, ScatNmu
          DO m = 1, ScatNmu
            Mt(m, l) = Mt(m, l) - 2d0 * ScatMu(m) / H * Ti(m) * Omg(1) * ScatWmu(l)
          END DO
        END DO
      END IF

      ! elimination of the previous depth: M = B - A D(k-1), r = r + A y(k-1)
      IF (k > 1) THEN
        Al = Ah * Omg(k - 1)
        DO l = 1, ScatNmu
          Wd(l) = 0d0
          DO i = 1, ScatNmu
            Wd(l) = Wd(l) + ScatWmu(i) * Dk(i, l, k - 1)
          END DO
        END DO
        Wy = 0d0
        DO i = 1, ScatNmu
          Wy = Wy + ScatWmu(i) * Yk(i, k - 1)
        END DO
        DO l = 1, ScatNmu
          DO m = 1, ScatNmu
            Mt(m, l) = Mt(m, l) - Am(m) * Dk(m, l, k - 1) - Al * Wd(l)
          END DO
        END DO
        DO m = 1, ScatNmu
          Rh(m, ScatNmu + 1) = Rh(m, ScatNmu + 1) + Am(m) * Yk(m, k - 1) + Al * Wy
        END DO
      END IF

      ! Gauss elimination without pivoting
      DO l = 1, ScatNmu
        F = 1d0 / Mt(l, l)
        DO m = l + 1, ScatNmu
          Mt(l, m) = Mt(l, m) * F
        END DO
        DO i = 1, ScatNmu + 1
          Rh(l, i) = Rh(l, i) * F
        END DO
        DO m = l + 1, ScatNmu
          F = Mt(m, l)
          DO i = l + 1, ScatNmu
            Mt(m, i) = Mt(m, i) - F * Mt(l, i)
          END DO
          DO i = 1, ScatNmu + 1
            Rh(m, i) = Rh(m, i) - F * Rh(l, i)
          END DO
        END DO
      END DO
      DO l = ScatNmu - 1, 1, -1
        DO m = l + 1, ScatNmu
          DO i = 1, ScatNmu + 1
            Rh(l, i) = Rh(l, i) - Mt(l, m) * Rh(m, i)
          END DO
        END DO
      END DO
      DO l = 1, ScatNmu
        DO m = 1, ScatNmu
          Dk(m, l, k) = Rh(m, l)
        END DO
        Yk(l, k) = Rh(l, ScatNmu + 1)
      END DO
    END DO

    ! back substitution and angle quadrature
    U = Yk(:, Ntau)
    J(Ntau) = SUM(ScatWmu * U)
    DO k = Ntau - 1, 1, -1
      Up = U
      DO m = 1, ScatNmu
        F = Yk(m, k)
        DO l = 1, ScatNmu
          F = F + Dk(m, l, k) * Up(l)
        END DO
        U(m) = F
      END DO
      J(k) = SUM(ScatWmu * U)
    END DO

  END SUBROUTINE ScatJPP

  ! Impact-parameter rays for spherical continuum scattering, precomputed once per model: one
  ! tangent ray per layer below the top and ScatNcore core rays with local mu equidistant at the
  ! reference radius; column mass and local mu along the rays; cubic-spline quadrature weights
  ! in local mu at every layer
  SUBROUTINE ScatRayInit

    INTEGER :: ir, k, i, l, Nn, Kref
    INTEGER :: Rn(Ntau + ScatNcore + 1)
    REAL(8) :: Rk(Ntau), P(Ntau + ScatNcore), Z(Ntau), Mumin, Mu
    REAL(8) :: Mn(Ntau + ScatNcore + 1), Wn(Ntau + ScatNcore + 1)

    ! layer radii and number of rays
    Rk = Radius + Atmos%Height
    NscRay = Ntau - 1 + ScatNcore
    IF (ALLOCATED(ScN)) DEALLOCATE(ScN, ScCore, ScM, ScMu, ScW)
    ALLOCATE(ScN(NscRay), ScCore(NscRay), ScM(Ntau, NscRay), ScMu(Ntau, NscRay), ScW(Ntau, NscRay))

    ! tangent rays: ray ir touches layer ir + 1
    DO ir = 1, Ntau - 1
      P(ir) = Rk(ir + 1)
      ScN(ir) = ir + 1
      ScCore(ir) = .FALSE.
    END DO

    ! core rays: local mu equidistant at the layer closest to the reference radius
    Kref = MINLOC(ABS(Atmos%Height), 1)
    Mumin = SQRT(MAX(0d0, 1d0 - (Rk(Ntau) / Rk(Kref))**2))
    DO l = 1, ScatNcore
      ir = Ntau - 1 + l
      Mu = Mumin + (1d0 - Mumin) * l / ScatNcore
      P(ir) = Rk(Kref) * SQRT(MAX(0d0, (1d0 - Mu) * (1d0 + Mu)))
      ScN(ir) = Ntau
      ScCore(ir) = .TRUE.
    END DO

    ! column mass and local mu along the rays
    ScM = 0d0
    ScMu = 0d0
    DO ir = 1, NscRay
      DO k = 1, ScN(ir)
        Z(k) = SQRT(MAX(0d0, (Rk(k) - P(ir)) * (Rk(k) + P(ir))))
        ScMu(k, ir) = Z(k) / Rk(k)
      END DO
      ScM(1, ir) = Atmos(1)%Rhox
      DO k = 2, ScN(ir)
        ScM(k, ir) = ScM(k-1, ir) + (Atmos(k)%Rhox - Atmos(k-1)%Rhox) * (Rk(k) + Rk(k-1)) / (Z(k) + Z(k-1))
      END DO
    END DO

    ! quadrature weights over the rays crossing each layer; mu = 0 at the top layer has zero path
    ScW = 0d0
    DO i = 1, Ntau
      Nn = 0
      IF (i == 1) THEN
        Nn = 1
        Mn(1) = 0d0
        Rn(1) = 0
      END IF
      DO ir = 1, NscRay
        IF (ScN(ir) < i) CYCLE
        Nn = Nn + 1
        Mn(Nn) = ScMu(i, ir)
        Rn(Nn) = ir
      END DO
      CALL SortPairs(Mn(1:Nn), Rn(1:Nn))
      CALL SplineIntWeights(Mn(1:Nn), Wn(1:Nn))
      DO l = 1, Nn
        IF (Rn(l) > 0) ScW(i, Rn(l)) = ScW(i, Rn(l)) + Wn(l)
      END DO
    END DO

  END SUBROUTINE ScatRayInit

  ! Mean intensity for coherent continuum scattering in spherical models, S = Qth + Omg J:
  ! variable Eddington factor method with second-order Feautrier formal solutions along the rays
  ! of ScatRayInit and the Hermitian spherical moment equation, ScatNvef passes from the
  ! plane-parallel solution
  SUBROUTINE ScatJSph(Xki, Omg, Qth, Bp, J)

    REAL(8), INTENT(IN) :: Xki(Ntau), Omg(Ntau), Qth(Ntau), Bp(Ntau)
    REAL(8), INTENT(OUT) :: J(Ntau)
    INTEGER :: ir, i, n, ip
    REAL(8) :: Rk(Ntau), Dtr(Ntau), Dt(Ntau), S(Ntau), D(Ntau), U(Ntau), Jm(Ntau), Km(Ntau)
    REAL(8) :: F(Ntau), Qs(Ntau), Dx(Ntau), Cf(Ntau), A2(Ntau), Ep(Ntau), Aq(Ntau)
    REAL(8) :: Ld(Ntau), Dd(Ntau), Ud(Ntau), Rd(Ntau)
    REAL(8) :: Lo(Ntau, NscRay), Cc(Ntau, NscRay), Mm(Ntau, NscRay), Bt(NscRay), Tt(NscRay), Ti(NscRay)
    REAL(8) :: H, H1, H2, Up, Di, Hs, G0, G1, Ah, Bh, Gh, Rhox(Ntau)

    ! layer radii and radial optical depth steps
    Rk = Radius + Atmos%Height
    Rhox = Atmos%Rhox
    CALL TauStep(Rhox, Xki, 1d0, Ntau, Dtr)
    Dtr(1:Ntau-1) = MAX(Dtr(1:Ntau-1), ScatDtMin)

    ! start from the plane-parallel solution on the radial scale
    CALL ScatJPP(Rhox, Xki, Omg, Qth, Bp, Ntau, J)
    S = Qth + Omg * J

    ! second-order Feautrier operators along the rays, factorised once
    DO ir = 1, NscRay
      n = ScN(ir)
      CALL TauStep(ScM(1:n, ir), Xki(1:n), 1d0, n, Dt(1:n))
      Dt(1:n-1) = MAX(Dt(1:n-1), ScatDtMin)
      H = Dt(1)
      Tt(ir) = 2d0 / H
      Di = 1d0 + 2d0 / H + 2d0 / (H * H)
      Up = -2d0 / (H * H)
      Mm(1, ir) = Di
      Cc(1, ir) = Up / Di
      DO i = 2, n
        IF (i < n) THEN
          H1 = Dt(i - 1)
          H2 = Dt(i)
          Lo(i, ir) = -2d0 / (H1 * (H1 + H2))
          Up = -2d0 / (H2 * (H1 + H2))
          Di = 1d0 - Lo(i, ir) - Up
        ELSE
          H = Dt(n - 1)
          Lo(n, ir) = -2d0 / (H * H)
          Up = 0d0
          IF (ScCore(ir)) THEN
            Di = 1d0 + 2d0 / H + 2d0 / (H * H)
          ELSE
            Di = 1d0 + 2d0 / (H * H)
          END IF
        END IF
        Mm(i, ir) = Di - Lo(i, ir) * Cc(i - 1, ir)
        Cc(i, ir) = Up / Mm(i, ir)
      END DO

      ! diffusion at the bottom of core rays
      Bt(ir) = 0d0
      IF (ScCore(ir)) Bt(ir) = 2d0 / H * (Bp(Ntau) + ScMu(Ntau, ir) * (Bp(Ntau) - Bp(Ntau - 1)) / Dtr(Ntau - 1))

      ! isothermal slab above the top layer: incident fraction of S(1)
      Ti(ir) = 0d0
      IF (TopBoundary > 0d0) Ti(ir) = 1d0 - ExpNeg(TopBoundary * Xki(1) * Atmos(1)%Rhox / ScMu(1, ir))
    END DO

    DO ip = 1, ScatNvef

      ! formal solutions along the rays and their angle moments
      Jm = 0d0
      Km = 0d0
      Hs = 0d0
      DO ir = 1, NscRay
        n = ScN(ir)
        D(1) = S(1) * (1d0 + Tt(ir) * Ti(ir)) / Mm(1, ir)
        DO i = 2, n
          D(i) = S(i)
          IF (i == n) D(i) = D(i) + Bt(ir)
          D(i) = (D(i) - Lo(i, ir) * D(i - 1)) / Mm(i, ir)
        END DO
        U(n) = D(n)
        DO i = n - 1, 1, -1
          U(i) = D(i) - Cc(i, ir) * U(i + 1)
        END DO
        DO i = 1, n
          Jm(i) = Jm(i) + ScW(i, ir) * U(i)
          Km(i) = Km(i) + ScW(i, ir) * ScMu(i, ir)**2 * U(i)
        END DO
        Hs = Hs + ScW(1, ir) * ScMu(1, ir) * (U(1) - Ti(ir) * S(1))
      END DO

      ! Eddington factor and sphericality factor: ln(r^2 q) = int (3f - 1)/(r f) dr + ln r_N^2
      F = Km / Jm
      Qs(Ntau) = 0d0
      DO i = Ntau - 1, 1, -1
        G0 = (3d0 * F(i) - 1d0) / (Rk(i) * F(i))
        G1 = (3d0 * F(i + 1) - 1d0) / (Rk(i + 1) * F(i + 1))
        Qs(i) = Qs(i + 1) + 0.5d0 * (G0 + G1) * (Rk(i) - Rk(i + 1))
      END DO
      DO i = 1, Ntau
        Qs(i) = EXP(Qs(i)) * (Rk(Ntau) / Rk(i))**2
        Cf(i) = F(i) * Qs(i) * Rk(i)**2
        A2(i) = Rk(i)**2 / Qs(i)
        Ep(i) = (1d0 - Omg(i)) * A2(i)
        Aq(i) = Qth(i) * A2(i)
      END DO
      DO i = 1, Ntau - 1
        Dx(i) = 0.5d0 * (Qs(i) + Qs(i + 1)) * Dtr(i)
      END DO

      ! Hermitian moment equation for G = f q r^2 J: d2G/dX2 = (r^2/q)(J - S), dX = q dtau
      H = Dx(1)
      Dd(1) = -Cf(1) / H - Rk(1)**2 * Hs / Jm(1) - H / 3d0 * Ep(1)
      Ud(1) = Cf(2) / H - H / 6d0 * Ep(2)
      Rd(1) = -H / 3d0 * Aq(1) - H / 6d0 * Aq(2)
      DO i = 2, Ntau - 1
        CALL HermiteCoef(Dx(i - 1), Dx(i), Ah, Bh, Gh)
        H = 0.5d0 * (Dx(i - 1) + Dx(i))
        Ah = Ah * H
        Bh = Bh * H
        Gh = Gh * H
        Ld(i) = Cf(i - 1) / Dx(i - 1) - Ah * Ep(i - 1)
        Dd(i) = -Cf(i) * (1d0 / Dx(i - 1) + 1d0 / Dx(i)) - Bh * Ep(i)
        Ud(i) = Cf(i + 1) / Dx(i) - Gh * Ep(i + 1)
        Rd(i) = -(Ah * Aq(i - 1) + Bh * Aq(i) + Gh * Aq(i + 1))
      END DO
      H = Dx(Ntau - 1)
      Ld(Ntau) = -Cf(Ntau - 1) / H + H / 6d0 * Ep(Ntau - 1)
      Dd(Ntau) = Cf(Ntau) / H + H / 3d0 * Ep(Ntau)
      Rd(Ntau) = Rk(Ntau)**2 * (Bp(Ntau) - Bp(Ntau - 1)) / Dtr(Ntau - 1) / 3d0 + &
                 H / 3d0 * Aq(Ntau) + H / 6d0 * Aq(Ntau - 1)

      ! tridiagonal solution
      Ud(1) = Ud(1) / Dd(1)
      Rd(1) = Rd(1) / Dd(1)
      DO i = 2, Ntau
        Di = Dd(i) - Ld(i) * Ud(i - 1)
        IF (i < Ntau) Ud(i) = Ud(i) / Di
        Rd(i) = (Rd(i) - Ld(i) * Rd(i - 1)) / Di
      END DO
      J(Ntau) = Rd(Ntau)
      DO i = Ntau - 1, 1, -1
        J(i) = Rd(i) - Ud(i) * J(i + 1)
      END DO
      S = Qth + Omg * J
    END DO

  END SUBROUTINE ScatJSph

  ! Normalised Hermitian weights of the three-point relation for nonuniform steps H1, H2
  SUBROUTINE HermiteCoef(H1, H2, Ah, Bh, Gh)

    REAL(8), INTENT(IN) :: H1, H2
    REAL(8), INTENT(OUT) :: Ah, Bh, Gh
    REAL(8) :: R1, R2, Det, Al, Ga

    R1 = (H2 * H2 - H1 * H1) / 6d0
    R2 = (H1**3 + H2**3) / 12d0
    Det = -H1 * H2 * H2 - H2 * H1 * H1
    Al = (R1 * H2 * H2 - H2 * R2) / Det
    Ga = (-H1 * R2 - R1 * H1 * H1) / Det
    Ah = 2d0 * Al / (H1 + H2)
    Gh = 2d0 * Ga / (H1 + H2)
    Bh = 1d0 - Ah - Gh

  END SUBROUTINE HermiteCoef

  ! Emergent Stokes vector (I,Q,U,V) for one wavelength via the polarised DELO-Bezier
  ! solver for plane-parallel models; the Zeeman projection angles are constant with depth
  SUBROUTINE StokesPrfPP(iwl, Src, Rhox, SPhi2, CPhi2, CPhi, S2Psi, C2Psi, Stokes, Jsc)

    INTEGER, INTENT(IN) :: iwl
    REAL(8), INTENT(IN) :: Src(Ntau), Rhox(Ntau)
    REAL(8), INTENT(IN) :: SPhi2(Nmu), CPhi2(Nmu), CPhi(Nmu), S2Psi(Nmu), C2Psi(Nmu)
    REAL(8), INTENT(OUT) :: Stokes(Nmu, 4)
    REAL(8), INTENT(IN), OPTIONAL :: Jsc(Ntau)        ! mean intensity of continuum scattering

    INTEGER :: im, itau, k, k1
    REAL(8) :: Php, Phb, Phr, Psp, Psb, Psr, Sabs, Sdis, PhiI, InvPhiI
    REAL(8) :: Epi, Esb, Esr, Eabs, ExI, ExQ, ExU, ExV
    REAL(8) :: PhiQ, PhiU, PhiV, PsiQ, PsiU, PsiV
    REAL(8) :: Dtau, Dtau05, Dtau2, Idtau2, Eps, Alpha, Beta, Gamma, GD
    REAL(8) :: XKI(Ntau), Deltau(Ntau), SRC4(4, Ntau), SRD(4, Ntau)
    REAL(8) :: XKA(4, 4), XKB(4, 4), QA(4, 4), QB(4, 4), AA(4, 4)
    REAL(8) :: XINT1(4), XINT2(4), XEQ(4)
    REAL(8), TARGET :: XK(4, 4, Ntau), XKD(4, 4, Ntau)
    REAL(8), POINTER :: pXK(:, :), pXKD(:, :)
    LOGICAL :: NlteOn

    ! NLTE source vector needed
    NlteOn = ALLOCATED(NlteExc) .OR. ALLOCATED(MagNlteExc)

    ! loop over limb angles
    DO im = 1, Nmu

      ! build the (normalized) propagation matrix and source vector at each depth
      DO itau = 1, Ntau
        Php = MagLineOpac(1, itau, iwl)      ! pi absorption
        Phb = MagLineOpac(2, itau, iwl)      ! blue sigma absorption
        Phr = MagLineOpac(3, itau, iwl)      ! red sigma absorption
        Psp = MagLineOpac(4, itau, iwl)      ! pi dispersion
        Psb = MagLineOpac(5, itau, iwl)      ! blue sigma dispersion
        Psr = MagLineOpac(6, itau, iwl)      ! red sigma dispersion

        ! total diagonal absorption (magnetic line + non-magnetic line + continuum)
        PhiI = 0.5d0 * (Php * SPhi2(im) + 0.5d0 * (Phr + Phb) * (1d0 + CPhi2(im))) &
             + LineOpac(itau, iwl) + ContOpac(itau, iwl)

        ! NLTE excess emissivity; total absorption floored at NlteOpacMin times the continuum
        IF (NlteOn) THEN
          ExI = PhiI
          ExQ = 0d0
          ExU = 0d0
          ExV = 0d0
          IF (ALLOCATED(MagNlteExc)) THEN
            Epi = MagNlteExc(1, itau, iwl)
            Esb = MagNlteExc(2, itau, iwl)
            Esr = MagNlteExc(3, itau, iwl)
            ExI = ExI + 0.5d0 * (Epi * SPhi2(im) + 0.5d0 * (Esr + Esb) * (1d0 + CPhi2(im)))
            Eabs = 0.5d0 * (Epi - 0.5d0 * (Esr + Esb)) * SPhi2(im)
            ExQ = Eabs * C2Psi(im)
            ExU = Eabs * S2Psi(im)
            ExV = 0.5d0 * (Esr - Esb) * CPhi(im)
          END IF
          IF (ALLOCATED(NlteExc)) ExI = ExI + NlteExc(itau, iwl)
          PhiI = MAX(PhiI, NlteOpacMin * ContOpac(itau, iwl))
        END IF

        ! propagation-matrix elements normalized by PhiI
        InvPhiI = 1d0 / PhiI
        Sabs = 0.5d0 * (Php - 0.5d0 * (Phr + Phb)) * SPhi2(im)
        PhiQ = Sabs * C2Psi(im) * InvPhiI
        PhiU = Sabs * S2Psi(im) * InvPhiI
        PhiV = 0.5d0 * (Phr - Phb) * CPhi(im) * InvPhiI
        Sdis = 0.5d0 * (Psp - 0.5d0 * (Psr + Psb)) * SPhi2(im)
        PsiQ = Sdis * C2Psi(im) * InvPhiI
        PsiU = Sdis * S2Psi(im) * InvPhiI
        PsiV = 0.5d0 * (Psr - Psb) * CPhi(im) * InvPhiI

        XKI(itau) = PhiI

        XK(1, 1, itau) =  0d0
        XK(1, 2, itau) =  PhiQ
        XK(1, 3, itau) =  PhiU
        XK(1, 4, itau) =  PhiV
        XK(2, 1, itau) =  PhiQ
        XK(2, 2, itau) =  0d0
        XK(2, 3, itau) =  PsiV
        XK(2, 4, itau) = -PsiU
        XK(3, 1, itau) =  PhiU
        XK(3, 2, itau) = -PsiV
        XK(3, 3, itau) =  0d0
        XK(3, 4, itau) =  PsiQ
        XK(4, 1, itau) =  PhiV
        XK(4, 2, itau) =  PsiU
        XK(4, 3, itau) = -PsiQ
        XK(4, 4, itau) =  0d0

        SRC4(1, itau) = Src(itau)
        SRC4(2, itau) = Src(itau) * PhiQ
        SRC4(3, itau) = Src(itau) * PhiU
        SRC4(4, itau) = Src(itau) * PhiV

        ! NLTE source vector: total emissivity over the floored absorption
        IF (NlteOn) THEN
          SRC4(1, itau) = Src(itau) * (ExI / PhiI)
          SRC4(2, itau) = SRC4(2, itau) + Src(itau) * ExQ * InvPhiI
          SRC4(3, itau) = SRC4(3, itau) + Src(itau) * ExU * InvPhiI
          SRC4(4, itau) = SRC4(4, itau) + Src(itau) * ExV * InvPhiI
        END IF
      END DO

      ! coherent continuum scattering: unpolarised emission in Stokes I
      IF (PRESENT(Jsc)) SRC4(1, :) = SRC4(1, :) + MIN(ScatOpac(:, iwl) / XKI, 1d0) * (Jsc - Src)

      ! monochromatic optical depth scale (using the total diagonal absorption)
      CALL TauStep(Rhox, XKI, Xmu(im), Ntau, Deltau)

      ! derivatives of the source vector and the absorption matrix
      CALL CentDer(Deltau, SRC4, 4, Ntau, SRD)
      pXK(1:16, 1:Ntau) => XK
      pXKD(1:16, 1:Ntau) => XKD
      CALL CentDer(Deltau, pXK, 16, Ntau, pXKD)

      ! bottom boundary condition (thermalized, unpolarized)
      XINT2 = 0d0
      XINT2(1) = SRC4(1, Ntau)
      XKB = MATMUL(XK(:, :, Ntau), XK(:, :, Ntau)) + XKD(:, :, Ntau)

      ! main loop of the polarised DELO-Bezier integrator
      DO k = Ntau - 1, 1, -1
        k1 = k + 1
        Dtau = Deltau(k)
        Dtau05 = 0.5d0 * Dtau
        Dtau2 = Dtau * Dtau
        Idtau2 = 1d0 / Dtau2

        ! terms of the RT-Bezier integral; optimal limit 5d-3
        IF (Dtau < 5d-3) THEN
          Eps = 1d0 - Dtau + 0.5d0 * Dtau2 - Dtau2 * Dtau / 6d0 + Dtau2 * Dtau2 / 24d0
          Alpha = Dtau / 3d0 - Dtau2 / 12d0 + Dtau2 * Dtau / 60d0
          Beta  = Dtau / 3d0 - Dtau2 * 0.25d0 + Dtau2 * Dtau * 0.1d0
          Gamma = Dtau / 3d0 - Dtau2 / 6d0 + Dtau2 * Dtau * 0.05d0
        ELSE
          IF (Dtau < 100d0) THEN
            Eps = EXP(-Dtau)
          ELSE
            Eps = 0d0
          END IF
          Alpha = (Dtau2 - 2d0 * Dtau + 2d0 - 2d0 * Eps) * Idtau2
          Beta  = (2d0 - (2d0 + 2d0 * Dtau + Dtau2) * Eps) * Idtau2
          Gamma = (2d0 * Dtau - 4d0 + (2d0 * Dtau + 4d0) * Eps) * Idtau2
        END IF
        Gamma = Gamma * 0.5d0

        XKA = XKB
        XKB = MATMUL(XK(:, :, k), XK(:, :, k)) + XKD(:, :, k)
        QA =  Dtau05 * XKA + (Dtau05 - 1d0) * XK(:, :, k1)
        QB = -Dtau05 * XKB - (Dtau05 + 1d0) * XK(:, :, k)

        AA = Ident + Alpha * XK(:, :, k) - Gamma * QB

        GD = Gamma * Dtau05
        XINT1 = Eps * XINT2 - Beta * MATMUL(XK(:, :, k1), XINT2) + Gamma * MATMUL(QA, XINT2) &
              + (Beta + Gamma) * SRC4(:, k1) - GD * MATMUL(XK(:, :, k1), SRC4(:, k1)) &
              + (Alpha + Gamma) * SRC4(:, k) + GD * MATMUL(XK(:, :, k), SRC4(:, k)) &
              + GD * (SRD(:, k) - SRD(:, k1))

        CALL Solve4x4(AA, XINT1, XINT2)
      END DO

      ! isothermal slab above the top layer; NLTE equilibrium from (1 + XK) XEQ = SRC4
      IF (TopBoundary > 0d0) THEN
        XEQ = 0d0
        XEQ(1) = SRC4(1, 1)
        IF (NlteOn) CALL Solve4x4(Ident + XK(:, :, 1), SRC4(:, 1), XEQ)
        XINT2 = XINT2 - XEQ
        CALL SlabStokes(XK(:, :, 1), TopBoundary * XKI(1) * Rhox(1) / Xmu(im), XINT2)
        XINT2 = XINT2 + XEQ
      END IF

      ! emergent Stokes vector at this limb angle
      Stokes(im, :) = XINT2
    END DO

  END SUBROUTINE StokesPrfPP

  ! Emergent Stokes vector (I,Q,U,V) for one wavelength via the polarised DELO-Bezier
  ! solver for spherical models. The propagation matrix is assembled along each ray using
  ! the geometry precomputed by SphereInit: the atmosphere is sampled through the ray map
  ! MapMu (identity for normal rays, mirrored for grazing rays) and the Zeeman projection
  ! angle arrays are depth-dependent, following the rotation of the local radial direction
  ! along the ray. Grazing rays start with a zero incoming Stokes vector at the far surface.
  SUBROUTINE StokesPrfSph(iwl, Src, SPhi2, CPhi2, CPhi, S2Psi, C2Psi, Stokes, Jsc)

    INTEGER, INTENT(IN) :: iwl
    REAL(8), INTENT(IN) :: Src(Ntau)
    REAL(8), INTENT(IN) :: SPhi2(2*Ntau, Nmu), CPhi2(2*Ntau, Nmu), CPhi(2*Ntau, Nmu)
    REAL(8), INTENT(IN) :: S2Psi(2*Ntau, Nmu), C2Psi(2*Ntau, Nmu)
    REAL(8), INTENT(OUT) :: Stokes(Nmu, 4)
    REAL(8), INTENT(IN), OPTIONAL :: Jsc(Ntau)        ! mean intensity of continuum scattering

    INTEGER :: im, itau, ia, k, k1, N
    REAL(8) :: Php, Phb, Phr, Psp, Psb, Psr, Sabs, Sdis, PhiI, InvPhiI
    REAL(8) :: Epi, Esb, Esr, Eabs, ExI, ExQ, ExU, ExV
    REAL(8) :: PhiQ, PhiU, PhiV, PsiQ, PsiU, PsiV
    REAL(8) :: Dtau, Dtau05, Dtau2, Idtau2, Eps, Alpha, Beta, Gamma, GD
    REAL(8) :: XKI(2*Ntau), Deltau(2*Ntau), SRC4(4, 2*Ntau), SRD(4, 2*Ntau)
    REAL(8) :: XKA(4, 4), XKB(4, 4), QA(4, 4), QB(4, 4), AA(4, 4)
    REAL(8) :: XINT1(4), XINT2(4), XEQ(4)
    REAL(8), TARGET :: XK(4, 4, 2*Ntau), XKD(4, 4, 2*Ntau)
    REAL(8), POINTER :: pXK(:, :), pXKD(:, :)
    LOGICAL :: NlteOn

    ! NLTE source vector needed
    NlteOn = ALLOCATED(NlteExc) .OR. ALLOCATED(MagNlteExc)

    ! loop over limb angles
    DO im = 1, Nmu

      ! number of points along this ray
      N = NtauMu(im)

      ! build the (normalized) propagation matrix and source vector at each ray point
      DO itau = 1, N
        ia = MapMu(itau, im)
        Php = MagLineOpac(1, ia, iwl)        ! pi absorption
        Phb = MagLineOpac(2, ia, iwl)        ! blue sigma absorption
        Phr = MagLineOpac(3, ia, iwl)        ! red sigma absorption
        Psp = MagLineOpac(4, ia, iwl)        ! pi dispersion
        Psb = MagLineOpac(5, ia, iwl)        ! blue sigma dispersion
        Psr = MagLineOpac(6, ia, iwl)        ! red sigma dispersion

        ! total diagonal absorption (magnetic line + non-magnetic line + continuum)
        PhiI = 0.5d0 * (Php * SPhi2(itau, im) + 0.5d0 * (Phr + Phb) * (1d0 + CPhi2(itau, im))) &
             + LineOpac(ia, iwl) + ContOpac(ia, iwl)

        ! NLTE excess emissivity; total absorption floored at NlteOpacMin times the continuum
        IF (NlteOn) THEN
          ExI = PhiI
          ExQ = 0d0
          ExU = 0d0
          ExV = 0d0
          IF (ALLOCATED(MagNlteExc)) THEN
            Epi = MagNlteExc(1, ia, iwl)
            Esb = MagNlteExc(2, ia, iwl)
            Esr = MagNlteExc(3, ia, iwl)
            ExI = ExI + 0.5d0 * (Epi * SPhi2(itau, im) + 0.5d0 * (Esr + Esb) * (1d0 + CPhi2(itau, im)))
            Eabs = 0.5d0 * (Epi - 0.5d0 * (Esr + Esb)) * SPhi2(itau, im)
            ExQ = Eabs * C2Psi(itau, im)
            ExU = Eabs * S2Psi(itau, im)
            ExV = 0.5d0 * (Esr - Esb) * CPhi(itau, im)
          END IF
          IF (ALLOCATED(NlteExc)) ExI = ExI + NlteExc(ia, iwl)
          PhiI = MAX(PhiI, NlteOpacMin * ContOpac(ia, iwl))
        END IF

        ! propagation-matrix elements normalized by PhiI
        InvPhiI = 1d0 / PhiI
        Sabs = 0.5d0 * (Php - 0.5d0 * (Phr + Phb)) * SPhi2(itau, im)
        PhiQ = Sabs * C2Psi(itau, im) * InvPhiI
        PhiU = Sabs * S2Psi(itau, im) * InvPhiI
        PhiV = 0.5d0 * (Phr - Phb) * CPhi(itau, im) * InvPhiI
        Sdis = 0.5d0 * (Psp - 0.5d0 * (Psr + Psb)) * SPhi2(itau, im)
        PsiQ = Sdis * C2Psi(itau, im) * InvPhiI
        PsiU = Sdis * S2Psi(itau, im) * InvPhiI
        PsiV = 0.5d0 * (Psr - Psb) * CPhi(itau, im) * InvPhiI

        XKI(itau) = PhiI

        XK(1, 1, itau) =  0d0
        XK(1, 2, itau) =  PhiQ
        XK(1, 3, itau) =  PhiU
        XK(1, 4, itau) =  PhiV
        XK(2, 1, itau) =  PhiQ
        XK(2, 2, itau) =  0d0
        XK(2, 3, itau) =  PsiV
        XK(2, 4, itau) = -PsiU
        XK(3, 1, itau) =  PhiU
        XK(3, 2, itau) = -PsiV
        XK(3, 3, itau) =  0d0
        XK(3, 4, itau) =  PsiQ
        XK(4, 1, itau) =  PhiV
        XK(4, 2, itau) =  PsiU
        XK(4, 3, itau) = -PsiQ
        XK(4, 4, itau) =  0d0

        SRC4(1, itau) = Src(ia)
        SRC4(2, itau) = Src(ia) * PhiQ
        SRC4(3, itau) = Src(ia) * PhiU
        SRC4(4, itau) = Src(ia) * PhiV

        ! NLTE source vector: total emissivity over the floored absorption
        IF (NlteOn) THEN
          SRC4(1, itau) = Src(ia) * (ExI / PhiI)
          SRC4(2, itau) = SRC4(2, itau) + Src(ia) * ExQ * InvPhiI
          SRC4(3, itau) = SRC4(3, itau) + Src(ia) * ExU * InvPhiI
          SRC4(4, itau) = SRC4(4, itau) + Src(ia) * ExV * InvPhiI
        END IF
      END DO

      ! coherent continuum scattering: unpolarised emission in Stokes I
      IF (PRESENT(Jsc)) THEN
        DO itau = 1, N
          ia = MapMu(itau, im)
          SRC4(1, itau) = SRC4(1, itau) + MIN(ScatOpac(ia, iwl) / XKI(itau), 1d0) * (Jsc(ia) - Src(ia))
        END DO
      END IF

      ! monochromatic optical depth scale along the ray (the geometrical path scaling is
      ! contained in the ray column-mass scale, so no division by mu)
      CALL TauStep(RhoxMu(1:N, im), XKI, 1d0, N, Deltau)

      ! derivatives of the source vector and the absorption matrix
      CALL CentDer(Deltau, SRC4, 4, N, SRD)
      pXK(1:16, 1:2*Ntau) => XK
      pXKD(1:16, 1:2*Ntau) => XKD
      CALL CentDer(Deltau, pXK, 16, N, pXKD)

      ! bottom boundary condition: thermalized and unpolarized for rays reaching the
      ! deepest layer, zero incoming Stokes vector for grazing rays
      XINT2 = 0d0
      IF (.NOT. GrazMu(im)) XINT2(1) = SRC4(1, N)
      XKB = MATMUL(XK(:, :, N), XK(:, :, N)) + XKD(:, :, N)

      ! isothermal slab above the top layer: emission entering grazing rays
      IF (TopBoundary > 0d0 .AND. GrazMu(im)) THEN
        XEQ = 0d0
        XEQ(1) = SRC4(1, N)
        IF (NlteOn) CALL Solve4x4(Ident + XK(:, :, N), SRC4(:, N), XEQ)
        XINT2 = XINT2 - XEQ
        CALL SlabStokes(XK(:, :, N), TopBoundary * XKI(N) * RhoxMu(1, im), XINT2)
        XINT2 = XINT2 + XEQ
      END IF

      ! main loop of the polarised DELO-Bezier integrator
      DO k = N - 1, 1, -1
        k1 = k + 1
        Dtau = Deltau(k)
        Dtau05 = 0.5d0 * Dtau
        Dtau2 = Dtau * Dtau
        Idtau2 = 1d0 / Dtau2

        ! terms of the RT-Bezier integral; optimal limit 5d-3
        IF (Dtau < 5d-3) THEN
          Eps = 1d0 - Dtau + 0.5d0 * Dtau2 - Dtau2 * Dtau / 6d0 + Dtau2 * Dtau2 / 24d0
          Alpha = Dtau / 3d0 - Dtau2 / 12d0 + Dtau2 * Dtau / 60d0
          Beta  = Dtau / 3d0 - Dtau2 * 0.25d0 + Dtau2 * Dtau * 0.1d0
          Gamma = Dtau / 3d0 - Dtau2 / 6d0 + Dtau2 * Dtau * 0.05d0
        ELSE
          IF (Dtau < 100d0) THEN
            Eps = EXP(-Dtau)
          ELSE
            Eps = 0d0
          END IF
          Alpha = (Dtau2 - 2d0 * Dtau + 2d0 - 2d0 * Eps) * Idtau2
          Beta  = (2d0 - (2d0 + 2d0 * Dtau + Dtau2) * Eps) * Idtau2
          Gamma = (2d0 * Dtau - 4d0 + (2d0 * Dtau + 4d0) * Eps) * Idtau2
        END IF
        Gamma = Gamma * 0.5d0

        XKA = XKB
        XKB = MATMUL(XK(:, :, k), XK(:, :, k)) + XKD(:, :, k)
        QA =  Dtau05 * XKA + (Dtau05 - 1d0) * XK(:, :, k1)
        QB = -Dtau05 * XKB - (Dtau05 + 1d0) * XK(:, :, k)

        AA = Ident + Alpha * XK(:, :, k) - Gamma * QB

        GD = Gamma * Dtau05
        XINT1 = Eps * XINT2 - Beta * MATMUL(XK(:, :, k1), XINT2) + Gamma * MATMUL(QA, XINT2) &
              + (Beta + Gamma) * SRC4(:, k1) - GD * MATMUL(XK(:, :, k1), SRC4(:, k1)) &
              + (Alpha + Gamma) * SRC4(:, k) + GD * MATMUL(XK(:, :, k), SRC4(:, k)) &
              + GD * (SRD(:, k) - SRD(:, k1))

        CALL Solve4x4(AA, XINT1, XINT2)
      END DO

      ! isothermal slab above the top layer: emergent ray
      IF (TopBoundary > 0d0) THEN
        XEQ = 0d0
        XEQ(1) = SRC4(1, 1)
        IF (NlteOn) CALL Solve4x4(Ident + XK(:, :, 1), SRC4(:, 1), XEQ)
        XINT2 = XINT2 - XEQ
        CALL SlabStokes(XK(:, :, 1), TopBoundary * XKI(1) * RhoxMu(1, im), XINT2)
        XINT2 = XINT2 + XEQ
      END IF

      ! emergent Stokes vector at this limb angle
      Stokes(im, :) = XINT2
    END DO

  END SUBROUTINE StokesPrfSph

  ! Solution of a 4x4 linear system by Gaussian elimination with partial pivoting
  SUBROUTINE Solve4x4(A, B, X)

    REAL(8), INTENT(IN) :: A(4, 4), B(4)
    REAL(8), INTENT(OUT) :: X(4)
    INTEGER :: i, j, k, ip
    REAL(8) :: M(4, 4), R(4), f, p, Swp

    M = A
    R = B

    ! forward elimination, each column pivoted on its largest remaining element
    DO k = 1, 3
      ip = k
      p = ABS(M(k, k))
      DO i = k + 1, 4
        IF (ABS(M(i, k)) > p) THEN
          p = ABS(M(i, k))
          ip = i
        END IF
      END DO
      IF (ip /= k) THEN
        DO j = k, 4
          Swp = M(k, j)
          M(k, j) = M(ip, j)
          M(ip, j) = Swp
        END DO
        Swp = R(k)
        R(k) = R(ip)
        R(ip) = Swp
      END IF
      p = 1d0 / M(k, k)
      DO i = k + 1, 4
        f = M(i, k) * p
        DO j = k + 1, 4
          M(i, j) = M(i, j) - f * M(k, j)
        END DO
        R(i) = R(i) - f * R(k)
      END DO
    END DO

    ! back substitution
    X(4) = R(4) / M(4, 4)
    X(3) = (R(3) - M(3, 4) * X(4)) / M(3, 3)
    X(2) = (R(2) - M(2, 3) * X(3) - M(2, 4) * X(4)) / M(2, 2)
    X(1) = (R(1) - M(1, 2) * X(2) - M(1, 3) * X(3) - M(1, 4) * X(4)) / M(1, 1)

  END SUBROUTINE Solve4x4

  ! Stokes vector X through a homogeneous slab of optical thickness T with the normalized
  ! propagation matrix M: X = exp(-T (1 + M)) X, by the Cayley-Hamilton expansion
  SUBROUTINE SlabStokes(M, T, X)

    REAL(8), INTENT(IN) :: M(4, 4), T
    REAL(8), INTENT(INOUT) :: X(4)
    REAL(8) :: Eta2, Rho2, EtaRho, H, W, A, B, S, D, Q, T2
    REAL(8) :: Ep, Em, E0, Ch, Sha, Co, Sib, C0, C1, C2, C3
    REAL(8) :: X1(4), X2(4), X3(4)

    ! invariants of the absorption and dispersion vectors
    Eta2 = M(1, 2)**2 + M(1, 3)**2 + M(1, 4)**2
    Rho2 = M(3, 4)**2 + M(4, 2)**2 + M(2, 3)**2
    EtaRho = M(1, 2) * M(3, 4) + M(1, 3) * M(4, 2) + M(1, 4) * M(2, 3)

    ! eigenvalues +-A and +-iB of M
    H = 0.5d0 * (Eta2 - Rho2)
    W = SQRT(H * H + EtaRho * EtaRho)
    A = SQRT(MAX(W + H, 0d0))
    B = SQRT(MAX(W - H, 0d0))
    S = A * A + B * B

    ! hyperbolic and trigonometric terms scaled by exp(-T)
    Ep = ExpNeg(T * (1d0 - A))
    Em = ExpNeg(T * (1d0 + A))
    E0 = ExpNeg(T)
    Ch = 0.5d0 * (Ep + Em)
    IF (A * T > 1d-4) THEN
      Sha = 0.5d0 * (Ep - Em) / A
    ELSE
      Sha = E0 * T * (1d0 + (A * T)**2 / 6d0)
    END IF
    Co = E0 * COS(B * T)
    IF (B * T > 1d-4) THEN
      Sib = E0 * SIN(B * T) / B
    ELSE
      Sib = E0 * T * (1d0 - (B * T)**2 / 6d0)
    END IF

    ! expansion coefficients; series for small S * T**2
    T2 = T * T
    IF (S * T2 > 1d-2) THEN
      C2 = (Ch - Co) / S
      C3 = -(Sha - Sib) / S
    ELSE
      D = A * A - B * B
      Q = A**4 - A * A * B * B + B**4
      C2 =  E0 * T2 * (0.5d0 + T2 * (D / 24d0 + T2 * Q / 720d0))
      C3 = -E0 * T2 * T * (1d0 / 6d0 + T2 * (D / 120d0 + T2 * Q / 5040d0))
    END IF
    C0 = Ch - A * A * C2
    C1 = -Sha - A * A * C3

    ! apply the matrix exponential
    X1 = MATMUL(M, X)
    X2 = MATMUL(M, X1)
    X3 = MATMUL(M, X2)
    X = C0 * X + C1 * X1 + C2 * X2 + C3 * X3

  END SUBROUTINE SlabStokes

  ! EXP(-X), zero for X >= 100
  PURE FUNCTION ExpNeg(X) RESULT(E)

    REAL(8), INTENT(IN) :: X
    REAL(8) :: E

    IF (X < 100d0) THEN
      E = EXP(-X)
    ELSE
      E = 0d0
    END IF

  END FUNCTION ExpNeg

  ! Auxilliary subroutine for DELO Bezier solver
  SUBROUTINE TauStep(Rhox, Xki, Xmu, N, Dtau)

    INTEGER :: N, k
    REAL(8) :: Rhox(N), Xki(N), Dtau(N)
    REAL(8) :: Xmu, Dx, Dx1, Der, Der1, Lambda, Yp

    Dx1 = (Rhox(2) - Rhox(1)) / Xmu
    Yp  = (Xki(2) - Xki(1)) / Dx1
    Dtau(1) = Dx1 * (Xki(2) + 2D0 * Xki(1) + Dx1 / 2D0 * Yp) / 3D0

    DO k = 2, N - 1
      Dx  = (Rhox(k) - Rhox(k - 1)) / Xmu
      Dx1 = (Rhox(k + 1) - Rhox(k)) / Xmu
      Der  = (Xki(k) - Xki(k - 1)) / Dx
      Der1 = (Xki(k + 1) - Xki(k)) / Dx1
      IF (Der * Der1 > 0D0) THEN
        Lambda = (1D0 + Dx1 / (Dx + Dx1)) / 3D0
        Yp = (Der / (Lambda * Der1 + (1D0 - Lambda) * Der)) * Der1
      ELSE
        Yp = 0D0
      END IF
      Dtau(k) = Dx1 * (Xki(k + 1) + 2D0 * Xki(k) + Dx1 / 2D0 * Yp) / 3D0
    END DO

  END SUBROUTINE TauStep

  ! Auxilliary subroutine for DELO Bezier solver
  SUBROUTINE CentDer(Dxx, Y, M, N, Yp)

    INTEGER :: M, N, k, j
    REAL(8) :: Dxx(N), Y(M, N), Yp(M, N)
    REAL(8) :: Dx, Dx1, InvDx, InvDx1, Der, Der1, Lambda, Lambda1

    DO k = 2, N - 1
      Dx  = Dxx(k - 1)
      Dx1 = Dxx(k)
      InvDx   = 1D0 / Dx
      InvDx1  = 1D0 / Dx1
      Lambda  = (1D0 + Dx1 / (Dx + Dx1)) / 3D0
      Lambda1 = 1D0 - Lambda
      DO j = 1, M
        Der  = (Y(j, k) - Y(j, k - 1)) * InvDx
        Der1 = (Y(j, k + 1) - Y(j, k)) * InvDx1
        IF (Der * Der1 .GT. 0D0) THEN
          Yp(j, k) = (Der / (Lambda * Der1 + Lambda1 * Der)) * Der1
        ELSE
          Yp(j, k) = 0D0
        END IF
      END DO
    END DO

    DO j = 1, M
      Yp(j, 1) = (Y(j, 2)   - Y(j, 1)) / Dxx(1)
      Yp(j, N) = (Y(j, N) - Y(j, N - 1)) / Dxx(N - 1)
    END DO

  END SUBROUTINE CentDer

END MODULE Solver
