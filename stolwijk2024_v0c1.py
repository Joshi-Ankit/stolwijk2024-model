"""
Stolwijk-2024 Human Thermoregulation Model
Revision v0c1: Translated to python from original MATLAB code

A twenty-five node whole-body thermal model resolving six anatomical
segments across four concentric tissue compartments, closed by a
well-mixed central blood pool. Passive transport, active regulation and
environmental exchange are advanced by an unconditionally stable
implicit scheme.


FORMULATION
-----------
The state vector T in R^25 evolves under

    C dT/dt = Lambda(u) T + s(T, u)

where C is the diagonal heat-capacitance operator, Lambda the coupling
operator assembled from intra-segmental conductance, perfusion exchange
with the pool and surface transfer, and s the source functional carrying
metabolism, regulatory effort and respiratory exchange. The regulator
state u is a functional of the thermoreceptor error field.

The scheme is A-stable, obtained by evaluating Lambda and the state on
the advanced level and the regulator on the retarded level:

    (C/h - Lambda(u^n)) T^(n+1) = (C/h) T^n + s(T^n, u^n)

Lambda is block-tridiagonal in the segmental blocks with a dense bordering
row and column carrying the pool. Each step is one factorisation and one
back-substitution of an order-25 dense system; the operator is
diagonally dominant and non-singular throughout the physiological range.


NODE TOPOLOGY
-------------
Segments are ordered head, trunk, arms, hands, legs, feet. Within a
segment the compartments run outward: core, muscle, fat, skin. Node j of
segment i is therefore 4i + l for compartment l in {0,1,2,3}, and index
24 is the pool. All vectors are zero-based; conductance entries TC[j]
couple j to j+1 and are null on the skin compartment.


CONTROL SYSTEM
--------------
Four effectors act on the passive system: vasodilatation and
vasoconstriction modulating cutaneous perfusion, eccrine secretion
setting the evaporative flux, and shivering augmenting muscular heat
production. Each is driven by a weighted integral of the cutaneous
thermoreceptor field combined with the head-core error, distributed to
the segments by fixed efferent weights, and modulated locally by a
Q10-type exponential in the local error.


INTERFACE
---------
main()              advance the model and return the state history
load_input_case()   ingest a boundary-condition workbook
write_workbook()    serialise the state history
plot_physiological()  render the principal trajectories


UNITS
-----
SI throughout. Temperatures are held in kelvin internally and reported in
degrees Celsius. Perfusion is expressed in litres per hour and converted
to thermal conductance by the specific heat of blood, 1.163 W h l^-1 K^-1.


DEPENDENCIES
------------
numpy, pandas, openpyxl, matplotlib.


REFERENCES
----------
Stolwijk, J. A. J. (1971) NASA CR-1855.
Stolwijk, J. A. J. and Hardy, J. D. (1966) Pflugers Archiv 291:129-162.
Joshi, A., Twidwell, B., Park, M., & Rykaczewski, K. (2025). Comparative analysis of thermoregulation models to assess heat strain in moderate to extreme heat. Journal of Thermal Biology, 127, 104035.
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


VERBOSE = False


# ---------------------------------------------------------------------------
#  Implicit integrator
# ---------------------------------------------------------------------------

def _implicit_step(T, C, dt, BF, TC, Q_bm, Q_shiv, Q_work_seg,
                   Q_sweat, h_total, SA, T_o, RES):
    """Advance the nodal system by one step of the implicit scheme.

    Assembles the coupling operator Lambda and the source vector s at the
    current regulator state, then returns the solution of

        (C/h - Lambda) T' = (C/h) T + s

    Lambda carries three contributions. Intra-segmental conductance
    populates the sub- and super-diagonal of each segmental block.
    Perfusion populates the bordering row and column against the pool,
    scaled by the specific heat of blood. Surface transfer enters the
    skin diagonal, its ambient forcing entering s through the operative
    temperature.

    Parameters
    ----------
    T           nodal temperature, K
    C           nodal heat capacitance, J K^-1
    dt          step, s
    BF          nodal effective perfusion, l h^-1
    TC          conductance from j to j+1, W K^-1
    Q_bm        basal metabolic production, W
    Q_shiv      shivering production by segment, W
    Q_work_seg  external work production by segment, W
    Q_sweat     evaporative flux by segment, W
    h_total     surface transfer coefficient by segment, W m^-2 K^-1
    SA          segmental surface area, m^2
    T_o         operative temperature by segment, K
    RES         respiratory exchange, W

    Returns
    -------
    ndarray of length 25, the advanced nodal temperature in K.
    """
    N = 25
    A = np.zeros((N, N))
    b = np.zeros(N)

    for i in range(6):
        k = 4 * i
        bf = 1.163 * BF[k:k + 4]

        # core
        A[k, k]     = -(bf[0] + TC[k])
        A[k, k + 1] = TC[k]
        A[k, 24]    = bf[0]
        b[k]        = Q_bm[k]

        # muscle
        A[k + 1, k]     = TC[k]
        A[k + 1, k + 1] = -(bf[1] + TC[k] + TC[k + 1])
        A[k + 1, k + 2] = TC[k + 1]
        A[k + 1, 24]    = bf[1]
        b[k + 1]        = Q_bm[k + 1] + Q_shiv[i] + Q_work_seg[i]

        # fat
        A[k + 2, k + 1] = TC[k + 1]
        A[k + 2, k + 2] = -(bf[2] + TC[k + 1] + TC[k + 2])
        A[k + 2, k + 3] = TC[k + 2]
        A[k + 2, 24]    = bf[2]
        b[k + 2]        = Q_bm[k + 2]

        # skin
        A[k + 3, k + 2] = TC[k + 2]
        A[k + 3, k + 3] = -(bf[3] + TC[k + 2] + h_total[i] * SA[i])
        A[k + 3, 24]    = bf[3]
        b[k + 3]        = Q_bm[k + 3] - Q_sweat[i] + h_total[i] * SA[i] * T_o[i]

    # Respiratory exchange is referred to the trunk core.
    b[4] -= RES

    # Pool closure: venous return from every perfused compartment.
    for j in range(24):
        A[24, j] = 1.163 * BF[j]
    A[24, 24] = -np.sum(1.163 * BF[:24])

    C_dt = C / dt
    M = np.diag(C_dt) - A
    rhs = C_dt * T + b

    return np.linalg.solve(M, rhs)


# ---------------------------------------------------------------------------
#  Solver
# ---------------------------------------------------------------------------

def main(write_excel=True, make_plot=True,
         outfile="TM_1966_Stolwijk_Figure7_V11_v0c1.xlsx",
         schedule=None, end_time_s=None, input_file=None):
    """Integrate the model over the prescribed exposure and return the history.

    Boundary conditions are taken from exactly one of three sources, in
    order of precedence: a workbook supplied through `input_file`, a phase
    list supplied through `schedule`, or the built-in reference exposure.

    Parameters
    ----------
    write_excel : bool
        Serialise the history to `outfile`.
    make_plot : bool
        Render the principal trajectories.
    outfile : str
        Destination workbook.
    schedule : list of (t_end_s, T_air_C, RH, met), optional
        Piecewise-constant exposure. The final entry sets the horizon.
    end_time_s : int, optional
        Explicit horizon override, s.
    input_file : str, optional
        Boundary-condition workbook. Supplies air and radiant temperature,
        humidity, air speed, metabolic rate, posture and the segmental
        clothing resistances at every step, and sets the horizon from the
        tabulated protocol. Takes precedence over `schedule`.

    Returns
    -------
    dict
        Time base and the full state history, sampled at the output
        interval. Temperatures in degrees Celsius.
    """

    # ---- Integration control -------------------------------------------
    dTime = 1                      # step, s
    start_time = 0                 # s
    end_time = 240 * 60            # horizon, s
    if schedule is not None:
        end_time = int(schedule[-1][0])
    if end_time_s is not None:
        end_time = int(end_time_s)
    input_blocks = None
    if input_file is not None:
        input_blocks, _dur_min = load_input_case(input_file)
        end_time = int(round(_dur_min * 60))

    outputInterval = 60            # sampling interval, s

    # ---- Subject anthropometry -----------------------------------------
    weight = 74.43                 # kg
    height = 1.81                  # m
    age = 30                       # yr

    # ---- Clothing ------------------------------------------------------
    # Segmental thermal and evaporative resistance, in segment order.
    Rc_cl = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0])   # m^2 K W^-1
    Re_cl = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0])   # m^2 Pa W^-1

    # ---- Psychrometrics ------------------------------------------------
    P_atm = 101325.0                           # Pa
    L_c = 16.5 / (P_atm / 101325.0)            # Lewis relation, K kPa^-1

    # ---- Passive system ------------------------------------------------
    # Nodal heat capacitance, J K^-1.
    C = np.array([9288.48,   1380.72,  920.48,   1004.16,
                  41086.88,  67571.6,  17782.0,  5062.64,
                  5899.44,   12719.36, 2426.72,  1799.12,
                  585.76,    251.04,   376.56,   711.28,
                  17740.16,  38367.28, 5983.12,  4518.72,
                  962.32,    251.04,   543.92,   920.48,
                  9414.00])

    # Basal metabolic production, W.
    Q_bm = np.array([14.93, 0.12, 0.13, 0.09,
                     52.78, 5.82, 2.48, 0.47,
                     0.81,  1.10, 0.20, 0.15,
                     0.09,  0.23, 0.03, 0.06,
                     2.59,  3.33, 0.50, 0.37,
                     0.15,  0.02, 0.05, 0.08,
                     0.00])

    # Basal effective perfusion, l h^-1.
    BFB = np.array([45.00,  0.12, 0.13, 1.44,
                    210.00, 6.00, 2.56, 2.10,
                    0.84,   1.14, 0.20, 0.50,
                    0.10,   0.24, 0.04, 2.00,
                    2.69,   3.43, 0.52, 2.85,
                    0.16,   0.02, 0.05, 3.00,
                    0.00])

    # Conductance from j to j+1, W K^-1. Null on the skin compartment.
    TC = np.array([1.605,  13.258, 16.049, 0.000,
                   1.593,  5.524,  23.027, 0.000,
                   1.396,  10.351, 30.471, 0.000,
                   6.397,  11.223, 11.514, 0.000,
                   10.467, 14.421, 74.432, 0.000,
                   16.282, 20.585, 16.398, 0.000,
                   0.000])

    # Nodal set point, K. Defines the null of the thermoreceptor error field.
    T_set = np.array([310.61, 308.69, 308.58, 308.35,
                      310.18, 309.57, 308.87, 307.93,
                      309.29, 307.86, 307.69, 307.34,
                      308.20, 308.17, 307.67, 307.59,
                      309.81, 309.29, 308.46, 307.25,
                      307.89, 307.78, 307.46, 307.39,
                      310.49])

    # ---- Segmental geometry and efferent weights ------------------------
    SA      = np.array([0.133,  0.680,  0.254,  0.095,  0.597,  0.130])   # m^2
    DF_work = np.array([0.000,  0.300,  0.080,  0.010,  0.600,  0.010])   # work
    DF_TR   = np.array([0.0695, 0.4935, 0.0686, 0.1845, 0.1505, 0.0334])  # afferent
    DF_VD   = np.array([0.1320, 0.3220, 0.0950, 0.1210, 0.2300, 0.1000])  # dilatation
    DF_VC   = np.array([0.0500, 0.1500, 0.0500, 0.3500, 0.0500, 0.3500])  # constriction
    DF_SW   = np.array([0.0810, 0.4810, 0.1540, 0.0310, 0.2180, 0.0350])  # secretion
    DF_SH   = np.array([0.0200, 0.8500, 0.0500, 0.0000, 0.0700, 0.0000])  # shivering

    # ---- State and workspace -------------------------------------------
    numTimeSteps = int(round((end_time - start_time) / dTime)) + 1
    resultIndex = 0
    T = T_set.copy()

    T_sk        = np.zeros(6)
    h_conv      = np.zeros(6)
    h_rad       = np.zeros(6)
    f_cl        = np.zeros(6)
    h_total     = np.zeros(6)
    T_o         = np.zeros(6)
    ERR         = np.zeros(25)
    WRM_skin    = np.zeros(6)
    CLD_skin    = np.zeros(6)
    BF_skin     = np.zeros(6)
    Q_shiv      = np.zeros(6)
    Psat_sk     = np.zeros(6)
    h_evap      = np.zeros(6)
    Q_sweat_max = np.zeros(6)
    Q_sweat     = np.zeros(6)
    Skin_wettedness = np.zeros(6)
    Q_work_seg  = np.zeros(6)
    BF          = np.zeros(25)
    SHL_sk      = np.zeros(6)
    LHL_sk      = np.zeros(6)
    THL_sk      = np.zeros(6)

    TimeStamp, T_output, w_sk_output, Q_storage_output = [], [], [], []
    T_ms_output, CO_output, Skin_wettedness_output, BF_output = [], [], [], []
    Qsk_latent_total_output, Qsk_sensible_total_output = [], []
    SHL_sk_output, LHL_sk_output, THL_sk_output, RES_output = [], [], [], []
    Tair_output, MRT_output, RH_air_output = [], [], []
    To_output, To_mean_output, v_air_output, met_output = [], [], [], []

    # ====================================================================
    #  Integration
    # ====================================================================
    for stepIndex in range(numTimeSteps):
        currentTime = start_time + stepIndex * dTime
        if VERBOSE:
            print(f"Current Time: {currentTime} s")

        # ---- Boundary conditions ---------------------------------------
        if input_blocks is not None:
            _b = block_at(input_blocks, currentTime / 60.0)
            T_air, MRT = _b["T_air"], _b["MRT"]
            RH_air, v_air, met = _b["RH"], _b["v_air"], _b["met"]
            posture = _b["posture"]
            Rc_cl, Re_cl = _b["Rc_cl"], _b["Re_cl"]
        elif schedule is not None:
            _ph = next((p for p in schedule if currentTime <= p[0]), schedule[-1])
            T_air, RH_air, met = _ph[1], _ph[2], _ph[3]
            MRT = T_air
            v_air = 0.1
            posture = "sitting"
        elif 0 <= currentTime <= 60 * 60:
            T_air = 28.1
            MRT = 28.1
            v_air = 0.1
            RH_air = 0.43
            met = 0.8
            posture = "sitting"
        elif 3600 < currentTime <= 3 * 3600:
            T_air = 47.8
            MRT = 47.8
            v_air = 0.1
            RH_air = 0.27
            met = 0.8
            posture = "sitting"
        elif 3600 < currentTime <= end_time:
            T_air = 28.3
            MRT = 28.3
            v_air = 0.1
            RH_air = 0.44
            met = 0.8
            posture = "sitting"

        # ---- Ambient state ---------------------------------------------
        T_air = T_air + 273.15
        MRT = MRT + 273.15

        Psat_air = np.exp(77.3450 + 0.0057 * T_air - 7235 / T_air) / T_air ** 8.2
        P_air = RH_air * Psat_air
        P_atm = 101325.0
        L_c = 16.5 / (P_atm / 101325.0)
        SA_total = SA.sum()

        # ---- Cutaneous state view --------------------------------------
        for i in range(6):
            k = 4 * i + 3
            T_sk[i] = T[k]

        # ---- Surface transfer coefficients -----------------------------
        # Regime selected by air speed and posture; radiant coefficients
        # are the posture-resolved view factors.
        if v_air >= 0.2:
            hc_a = np.array([15.00, 13.67, 17.00, 20.00, 15.02, 15.10])
            hc_b = np.array([0.62,  0.57,  0.60,  0.60,  0.68,  0.62])
            h_rad = np.array([4.89, 4.26, 4.49, 4.21, 5.08, 6.14])
            h_conv = np.zeros(6)
            for i in range(6):
                h_conv[i] = hc_a[i] * (v_air ** hc_b[i])
            if VERBOSE:
                print("Forced convection, standing")

        if posture == "sitting" and v_air < 0.2:
            h_conv = np.array([4.75, 2.49, 3.69, 2.06, 2.98, 2.62])
            h_rad  = np.array([4.96, 4.27, 4.59, 4.74, 4.44, 6.36])
            if VERBOSE:
                print("Natural convection, sitting")
        elif posture == "supine" and v_air < 0.2:
            hc_a = np.array([1.11, 1.21, 1.49, 2.18, 0.67, 0.20])
            hc_b = np.array([0.35, 0.05, 0.70, 0.30, 0.49, 0.62])
            h_conv = np.zeros(6)
            for i in range(6):
                h_conv[i] = hc_a[i] * (abs(T[4 * i + 3] - T_air) ** hc_b[i])
            h_rad = np.array([5.48, 3.46, 4.52, 4.12, 5.03, 6.09])
            if VERBOSE:
                print("Natural convection, supine")
        elif posture == "standing" and v_air < 0.2:
            h_conv = np.array([4.48, 2.91, 3.59, 3.67, 2.53, 2.04])
            h_rad  = np.array([4.89, 4.26, 4.49, 4.21, 5.08, 6.14])
            if VERBOSE:
                print("Natural convection, standing")

        # ---- Clothed surface reduction ---------------------------------
        # Series resistance through the ensemble, referred to the nude
        # area and closed by the operative temperature.
        for i in range(6):
            f_cl[i] = 1.00 + 1.81 * Rc_cl[i]
            h_total[i] = (Rc_cl[i] + 1 / (f_cl[i] * (h_conv[i] + h_rad[i]))) ** -1
            T_o[i] = (h_conv[i] * T_air + h_rad[i] * MRT) / (h_conv[i] + h_rad[i])

        # ================================================================
        #  Regulation
        # ================================================================

        # ---- Thermoreceptor error field --------------------------------
        WRM = np.zeros(25)
        CLD = np.zeros(25)
        for j in range(25):
            ERR[j] = T[j] - T_set[j]
            WRM[j] = max(ERR[j], 0.0)
            CLD[j] = abs(min(ERR[j], 0.0))

        # ---- Afferent integration --------------------------------------
        for i in range(6):
            k = 4 * i + 3
            WRM_skin[i] = WRM[k] * DF_TR[i]
            CLD_skin[i] = CLD[k] * (DF_TR[i])
        WRMS = WRM_skin.sum()
        CLDS = CLD_skin.sum()

        # ---- Cutaneous perfusion ---------------------------------------
        # Dilatation acts additively on the basal flow, constriction
        # multiplicatively on its reciprocal; the local exponential is a
        # Q10 term in the segmental error. Flow is capped at the
        # cutaneous conductance limit.
        VD = max((117.0 * ERR[0]) + (7.5 * (WRMS - CLDS)), 0.0)
        VC = max((-5.0 * ERR[0]) + (-5.0 * (WRMS - CLDS)), 0.0)

        for i in range(6):
            k = 4 * i + 3
            BF_skin[i] = ((BFB[k] + (DF_VD[i] * VD)) / (1 + DF_VC[i] * VC)) * (2 ** (ERR[k] / 6))
            BF_skin[i] = min(BF_skin[i], 90.0)

        # ---- Shivering -------------------------------------------------
        Shivering = 24.36 * -ERR[0] * CLDS
        for i in range(6):
            Q_shiv[i] = DF_SH[i] * Shivering

        # ---- Eccrine secretion and evaporation -------------------------
        # Secretion is distributed by efferent weight and modulated by a
        # Q10 term in the local error, then referred to the environment
        # through the segmental evaporative admittance. Wettedness closes
        # the flux against the maximum the ensemble and psychrometry
        # admit.
        for i in range(6):
            k = 4 * i + 3
            Psat_sk[i] = np.exp(77.3450 + 0.0057 * T[k] - 7235 / T[k]) / T[k] ** 8.2
        for i in range(6):
            h_evap[i] = (Re_cl[i] + 1 / ((f_cl[i] * h_conv[i] * L_c) / 1000)) ** -1
            Q_sweat_max[i] = (h_evap[i] * (Psat_sk[i] - P_air)) * SA[i]
        SW = max((371.2 * ERR[0]) + (33.64 * (WRMS - CLDS)), 0.0)
        for i in range(6):
            k = 4 * i + 3
            Q_sweat[i] = (DF_SW[i] * SW * 2 ** (ERR[k] / 10))
            Q_sweat[i] = min(Q_sweat[i], Q_sweat_max[i])
            Skin_wettedness[i] = 0.06 + (0.94 * (Q_sweat[i] / Q_sweat_max[i]))

        for i in range(6):
            Q_sweat[i] = Skin_wettedness[i] * h_evap[i] * (Psat_sk[i] - P_air) * SA[i]

        # ---- Metabolic production --------------------------------------
        # Production above the basal reference is partitioned into
        # external work and dissipated heat, the latter distributed to the
        # working musculature.
        Q_total = met * 58.15 * SA_total
        if Q_total - 86.45 > 0:
            Q_work = (Q_total - 86.45) * 0.78
        else:
            Q_work = 0.0
        for i in range(6):
            Q_work_seg[i] = Q_work * DF_work[i]

        # ---- Effective perfusion ---------------------------------------
        # Muscular flow tracks its own thermogenesis; cutaneous flow is
        # the regulated value.
        for i in range(6):
            k = 4 * i
            BF[k]     = BFB[k]
            BF[k + 1] = BFB[k + 1] + (Q_shiv[i] + Q_work_seg[i]) / 1.163
            BF[k + 2] = BFB[k + 2]
            BF[k + 3] = BF_skin[i]

        # ---- Surface fluxes --------------------------------------------
        for i in range(6):
            k = 4 * i + 3
            SHL_sk[i] = ((h_total[i] * (T[k] - T_o[i])) * SA[i])
            LHL_sk[i] = Q_sweat[i]
            THL_sk[i] = SHL_sk[i] + LHL_sk[i]

        # ---- Respiratory exchange --------------------------------------
        res_sh = 0.0014 * ((34 + 273.15) - T_air)
        res_lh = 0.0173 * (5.87 - (P_air / 1000))
        RES = (res_sh + res_lh) * Q_total

        # ================================================================
        #  Advance
        # ================================================================
        T_new = _implicit_step(T, C, dTime, BF, TC, Q_bm, Q_shiv, Q_work_seg,
                               Q_sweat, h_total, SA, T_o, RES)

        # ---- Derived quantities ----------------------------------------
        T_ms_v = np.zeros(6)
        To_mean_v = np.zeros(6)
        w_sk_v = np.zeros(6)
        for i in range(6):
            k = 4 * i + 3
            T_ms_v[i] = (T_new[k] * (SA[i] / SA_total))
            To_mean_v[i] = (T_o[i] * (SA[i] / SA_total))
            w_sk_v[i] = (Skin_wettedness[i] * (SA[i] / SA_total))
        T_ms = T_ms_v.sum()
        To_mean = To_mean_v.sum()
        w_sk = w_sk_v.sum()

        Qsk_latent_total = LHL_sk.sum()
        Qsk_sensible_total = SHL_sk.sum()
        CO = BF[:24].sum()
        Q_storage = (Q_total - (0.22 * Q_work) - LHL_sk.sum()
                     - SHL_sk.sum() - RES)

        # ---- Sampling --------------------------------------------------
        if currentTime % outputInterval == 0:
            TimeStamp.append(currentTime)
            T_output.append((T_new - 273.15).copy())
            w_sk_output.append(w_sk)
            Q_storage_output.append(Q_storage)
            T_ms_output.append(T_ms - 273.15)
            CO_output.append(CO)
            Skin_wettedness_output.append(Skin_wettedness.copy())
            BF_output.append(BF[:24].copy())

            Qsk_latent_total_output.append(Qsk_latent_total)
            Qsk_sensible_total_output.append(Qsk_sensible_total)
            SHL_sk_output.append(SHL_sk.copy())
            LHL_sk_output.append(LHL_sk.copy())
            THL_sk_output.append(THL_sk.copy())
            RES_output.append(RES)

            Tair_output.append(T_air - 273.15)
            MRT_output.append(MRT - 273.15)
            RH_air_output.append(RH_air)
            To_output.append((T_o - 273.15).copy())
            To_mean_output.append(To_mean - 273.15)
            v_air_output.append(v_air)
            met_output.append(met)
            resultIndex += 1

        T = T_new.copy()

    # ---- History -------------------------------------------------------
    res = dict(
        TimeStamp=np.array(TimeStamp, float) / 60.0,
        T_output=np.array(T_output),
        w_sk_output=np.array(w_sk_output),
        Q_storage_output=np.array(Q_storage_output),
        T_ms_output=np.array(T_ms_output),
        CO_output=np.array(CO_output),
        Skin_wettedness_output=np.array(Skin_wettedness_output),
        BF_output=np.array(BF_output),
        Qsk_latent_total_output=np.array(Qsk_latent_total_output),
        Qsk_sensible_total_output=np.array(Qsk_sensible_total_output),
        SHL_sk_output=np.array(SHL_sk_output),
        LHL_sk_output=np.array(LHL_sk_output),
        THL_sk_output=np.array(THL_sk_output),
        RES_output=np.array(RES_output),
        Tair_output=np.array(Tair_output),
        MRT_output=np.array(MRT_output),
        RH_air_output=np.array(RH_air_output),
        To_output=np.array(To_output),
        To_mean_output=np.array(To_mean_output),
        v_air_output=np.array(v_air_output),
        met_output=np.array(met_output),
    )
    res["NetQ_storage_output"] = np.cumsum(res["Q_storage_output"])

    if write_excel:
        write_workbook(res, outfile)
    if make_plot:
        plot_physiological(res)
    return res


# ---------------------------------------------------------------------------
#  Boundary-condition ingest
# ---------------------------------------------------------------------------

def load_input_case(path):
    """Read a boundary-condition workbook into a piecewise-constant protocol.

    The workbook is model-neutral: one row per block of constant
    conditions, clothing given as total thermal and evaporative
    resistance per segment in the model's own units.

    Interval convention: block k governs t_start_min <= t < t_end_min,
    the terminal block closing on both ends. Adjacent blocks share a
    boundary, so a transition takes effect at the stated minute.

    Returns
    -------
    (blocks, duration_min)
        `blocks` is a list of dicts ready for the integration loop.

    Raises
    ------
    AssertionError
        If the protocol does not tile [0, duration] without gap or overlap.
    """
    df = pd.read_excel(path, sheet_name="Input_data")
    seg = ["Head", "Trunk", "Arms", "Hands", "Legs", "Feet"]
    blocks = []
    for _, row in df.iterrows():
        blocks.append(dict(
            t0=float(row["t_start_min"]), t1=float(row["t_end_min"]),
            T_air=float(row["T_air_C"]), MRT=float(row["MRT_C"]),
            RH=float(row["RH_frac"]), v_air=float(row["v_air_ms"]),
            met=float(row["met"]), posture=str(row["posture"]).strip(),
            Rc_cl=np.array([float(row["Rct_%s_m2KW" % s]) for s in seg]),
            Re_cl=np.array([float(row["Ret_%s_m2PaW" % s]) for s in seg])))
    assert blocks[0]["t0"] == 0.0, "%s: first block starts at %g, not 0" % (path, blocks[0]["t0"])
    for a, b in zip(blocks, blocks[1:]):
        assert a["t1"] == b["t0"], "%s: gap or overlap at t = %g min" % (path, a["t1"])
    return blocks, blocks[-1]["t1"]


def block_at(blocks, t_min):
    """Return the block governing minute `t_min` under the interval convention."""
    for b in blocks:
        if b["t0"] <= t_min < b["t1"]:
            return b
    if t_min == blocks[-1]["t1"]:
        return blocks[-1]
    raise ValueError("t = %g min is covered by no block" % t_min)


# ---------------------------------------------------------------------------
#  Serialisation
# ---------------------------------------------------------------------------

def write_workbook(r, filename):
    """Write the state history to a multi-sheet workbook."""
    ts = r["TimeStamp"]

    def spread(name, arr):
        return {f"{name}_{j+1}": arr[:, j] for j in range(arr.shape[1])}

    sheets = {
        "Summary": pd.DataFrame({
            "TimeStamp": ts,
            "Mean skin temperature (°C)": r["T_ms_output"],
            "Core temperature (°C)": r["T_output"][:, 4],
            "Skin wettedness (mean) (-)": r["w_sk_output"],
            "CO_output (l/h)": r["CO_output"]}),
        "Ambient TCition": pd.DataFrame({
            "TimeStamp": ts,
            "Air temperature (°C)": r["Tair_output"],
            "Mean radiant temperature (°C)": r["MRT_output"],
            "Operating temperature (mean) (°C)": r["To_mean_output"],
            "Relative humidity (-) (°C)": r["RH_air_output"],
            "Air speed (m/s)": r["v_air_output"],
            "Metabolic rate (met)": r["met_output"]}),
        "Heat exchange": pd.DataFrame({
            "TimeStamp": ts,
            "Sensible heat loss from skin (W)": r["Qsk_sensible_total_output"],
            "Latent heat loss from skin (W)": r["Qsk_latent_total_output"],
            "Respiratory heat loss (W)": r["RES_output"],
            "Total Heat storage (W)": r["Q_storage_output"]}),
        "Local temperature": pd.DataFrame({"TimeStamp": ts, **spread("Temperature (°C)", r["T_output"])}),
        "Local skin wettedness": pd.DataFrame({"TimeStamp": ts, **spread("Skin_wettedness (-)", r["Skin_wettedness_output"])}),
        "Local sensible heat loss": pd.DataFrame({"TimeStamp": ts, **spread("Sensible heat loss skin (W)", r["SHL_sk_output"])}),
        "Local latent heat loss": pd.DataFrame({"TimeStamp": ts, **spread("Latent heat loss skin (W)", r["LHL_sk_output"])}),
        "Local blood flow": pd.DataFrame({"TimeStamp": ts, **spread("Blood flow (l/hr)", r["BF_output"])}),
    }
    with pd.ExcelWriter(filename, engine="openpyxl") as xl:
        for name, df in sheets.items():
            df.to_excel(xl, sheet_name=name, index=False)


def plot_physiological(r, filename="physiological_measurements_v0c1.png"):
    """Render core and mean skin temperature against time."""
    fig = plt.figure(figsize=(5, 4))
    plt.plot(r["TimeStamp"], r["T_output"][:, 4], linewidth=2, label="Core Temperature")
    plt.plot(r["TimeStamp"], r["T_ms_output"], linewidth=2, label="Mean Skin Temperature")
    plt.xlabel("Time (min)")
    plt.ylabel("Temperature (°C)")
    plt.legend()
    plt.suptitle("Physiological Measurements", fontsize=14)
    fig.tight_layout()
    fig.savefig(filename, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    r = main()
    print(f"{len(r['TimeStamp'])} output rows, t = {r['TimeStamp'][0]:.0f}..{r['TimeStamp'][-1]:.0f} min")
    for t in (0, 30, 60, 120, 180, 240):
        i = int(np.argmin(np.abs(r["TimeStamp"] - t)))
        print(f"  t={t:3d} min  T_core={r['T_output'][i,4]:6.2f}  T_skin_mean={r['T_ms_output'][i]:6.2f}  "
              f"w={r['w_sk_output'][i]:5.3f}  CO={r['CO_output'][i]:7.2f} l/h  "
              f"Esk={r['Qsk_latent_total_output'][i]:7.2f} W  RES={r['RES_output'][i]:5.2f} W")
