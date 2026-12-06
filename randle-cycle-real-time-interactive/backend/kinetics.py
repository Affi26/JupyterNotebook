import numpy as np
import math


# ------------------------------------------------------------
# Kinetic parameters
#
# Centralized parameter repository.
# All model equations should read values from here.
#
# Units are currently phenomenological/arbitrary.
# ------------------------------------------------------------

PARAMS = {

    "GLUT4": {
        "Vmax": 1.0,
        "Km": 5.0,
        "alpha_Cit": 1.0
    },

    "HK": {
        "Vmax": 0.5,
        "Km": 0.1
    },

    "PGI": {
        "Vmax": 0.2,
        "Km": 0.2
    },

    "GS": {
        "Vmax": 1.0,
        "Km": 1.0
    },

    "PFK": {
        "Vmax": 0.1,
        "Km": 6.0,
        "alpha_Cit": 1.0
    },

    "LG": {
        "Vmax": 0.5,
        "Km": 0.5
    },

    "PDH": {
        "Vmax": 1.0,
        "Km": 0.05,
        "alpha_AcCoA": 1.0
    },

    "LDH": {
        "Vmax": 1.0,
        "Km": 1.0
    },

    "CD36": {
        "Vmax": 0.01,
        "Km": 0.0001
    },

    "TAG": {
        "Vmax": 1.0,
        "Km": 1.0,
        "K_Glc": 1.0
    },

    "CPT1": {
        "Vmax": 0.05,
        "Km": 0.007,
        "alpha_Mal": 1.0
    },

    "BetaOx": {
        "Vmax": 0.01,
        "Km": 0.05
    },

    "Citrate": {
        "Vmax": 1.0,
        "Km": 1.0
    },

    "ACL_ACC": {
        "Vmax": 0.4,
        "Km": 0.4,
        "K_ins": 1.0
    },

    "FAS": {
        "Vmax": 0.1,
        "Km": 0.006,
        "K_Glc": 1.0
    },

    "ATP": {
        "K_draw": 1.0,
        "k_ATP": 1.0,
        "k_ATP_Cit": 1.0
    }
}


# ------------------------------------------------------------
# Canonical model metadata
# ------------------------------------------------------------

STATE_NAMES = [
    "Glc_ext",
    "Glc",
    "Glc6P",
    "Fru6P",
    "Fru16P2",
    "Pyruvate",
    "AcCoA",
    "Cit",
    "LCFA_ext",
    "LCFA_CoA_cyto",
    "LCFA_CoA_mito",
    "Mal",
    "TAG"
]

STATE_INDEX = {
    name: i
    for i, name in enumerate(STATE_NAMES)
}

DEFAULT_STATE = np.zeros(len(STATE_NAMES))


def state_to_dict(state):
    """
    Convert state vector to named dictionary.

    Used by websocket transport and frontend
    visualization.
    """

    return {
        name: float(state[i])
        for i, name in enumerate(STATE_NAMES)
    }


# ------------------------------------------------------------
# Canonical flux functions
#
# These functions are now the single source of truth for
# all kinetic rate equations.
#
# ODEs and visualization code should call these functions
# rather than implementing equations themselves.
# ------------------------------------------------------------


def v_GLUT4(Glc_ext, Cit):

    p = PARAMS["GLUT4"]

    return ( p["Vmax"] * Glc_ext / (p["Km"] + Glc_ext + 1e-12) * (1.0 / (1.0 + p["alpha_Cit"] * Cit)) )


def v_HK(Glc):

    p = PARAMS["HK"]

    return ( p["Vmax"] * Glc / (p["Km"] + Glc + 1e-12) )


def v_PGI(Glc6P):

    p = PARAMS["PGI"]

    return ( p["Vmax"] * Glc6P / (p["Km"] + Glc6P + 1e-12) )


def v_GS(Glc6P):

    p = PARAMS["GS"]

    return ( p["Vmax"] * Glc6P / (p["Km"] + Glc6P + 1e-12) )


def v_PFK(Fru6P, Cit):

    p = PARAMS["PFK"]

    return ( p["Vmax"] * Fru6P / (p["Km"] + Fru6P + 1e-12) * (1.0 / (1.0 + p["alpha_Cit"] * Cit)) )


def v_LG(Fru16P2):

    p = PARAMS["LG"]

    return ( p["Vmax"] * Fru16P2 / (p["Km"] + Fru16P2 + 1e-12) )


def v_PDH(Pyruvate, AcCoA):

    p = PARAMS["PDH"]

    return ( p["Vmax"] * Pyruvate / (p["Km"] + Pyruvate + 1e-12) * (1.0 / (1.0 + p["alpha_AcCoA"] * AcCoA)) )


def v_LDH(Pyruvate):

    p = PARAMS["LDH"]

    return ( p["Vmax"] * Pyruvate / (p["Km"] + Pyruvate + 1e-12) )


def v_CD36(LCFA_ext):

    p = PARAMS["CD36"]

    return ( p["Vmax"] * LCFA_ext / (p["Km"] + LCFA_ext + 1e-12) )


def v_CPT1(LCFA_CoA_cyto, Mal):

    p = PARAMS["CPT1"]

    return ( p["Vmax"] * LCFA_CoA_cyto / (p["Km"] + LCFA_CoA_cyto + 1e-12) * (1.0 / (1.0 + p["alpha_Mal"] * max(Mal, 0.0))) )


def v_BetaOx(LCFA_CoA_mito):

    p = PARAMS["BetaOx"]

    return ( p["Vmax"] * LCFA_CoA_mito / (p["Km"] + LCFA_CoA_mito + 1e-12) )


def v_CitrateProd(AcCoA):

    p = PARAMS["Citrate"]

    return ( p["Vmax"] * AcCoA / (p["Km"] + AcCoA + 1e-12) )


def v_ACL_ACC(Cit, Glc):

    p = PARAMS["ACL_ACC"]

    return ( p["Vmax"] * Cit / (p["Km"] + Cit + 1e-12) * (Glc / (p["K_ins"] + Glc + 1e-12)) )


def v_FAS(Mal, Glc):

    p = PARAMS["FAS"]

    Mal_pos = max(Mal, 0.0)

    return ( p["Vmax"] * (Mal_pos / (p["Km"] + Mal_pos + 1e-12)) * (Glc / (p["K_Glc"] + Glc + 1e-12)) )


def v_TAG(LCFA_CoA_cyto, Glc):

    p = PARAMS["TAG"]

    return ( p["Vmax"] * LCFA_CoA_cyto / (p["Km"] + LCFA_CoA_cyto + 1e-12) * (Glc / (p["K_Glc"] + Glc + 1e-12)) )


def v_ATP_draw(AcCoA, ATP_draw):

    p = PARAMS["ATP"]

    return ( p["k_ATP"] * ATP_draw * (AcCoA / (p["K_draw"] + AcCoA + 1e-12)) )


def v_ATP_citrate(Cit, ATP_draw):

    p_atp = PARAMS["ATP"]
    p_cit = PARAMS["Citrate"]

    return ( p_atp["k_ATP_Cit"] * ATP_draw * Cit / (p_cit["Km"] + Cit + 1e-12) )

    



def dGlc_ext_dt(Glc_ext, Cit, Glc_in):

    return ( Glc_in - v_GLUT4(Glc_ext, Cit) )


def dGlc_dt(Glc, Glc_ext, Cit):

    return ( v_GLUT4(Glc_ext, Cit) - v_HK(Glc) )


def dGlc6P_dt(Glc6P, Glc):

    return ( v_HK(Glc) - v_PGI(Glc6P) - v_GS(Glc6P) )


def dFru6P_dt(Fru6P, Glc6P, Cit):

    return ( v_PGI(Glc6P) - v_PFK(Fru6P, Cit) )


def dFru16P2_dt(Fru16P2, Fru6P, Cit):

    return ( v_PFK(Fru6P, Cit) - v_LG(Fru16P2) )


def dPyruvate_dt(Pyruvate, Fru16P2, AcCoA):

    return ( 2.0 * v_LG(Fru16P2) - v_PDH(Pyruvate, AcCoA) - v_LDH(Pyruvate) )


def dLCFA_ext_dt(LCFA_ext, LCFA_in):

    return ( LCFA_in - v_CD36(LCFA_ext) )


def dLCFA_CoA_cyto_dt(LCFA_ext, LCFA_CoA_cyto, Mal, Glc):

    return ( v_CD36(LCFA_ext) + v_FAS(Mal, Glc) - v_CPT1(LCFA_CoA_cyto, Mal) - v_TAG(LCFA_CoA_cyto, Glc) )


def dLCFA_CoA_mito_dt(LCFA_CoA_cyto, LCFA_CoA_mito, Mal):

    return ( v_CPT1(LCFA_CoA_cyto, Mal) - v_BetaOx(LCFA_CoA_mito) )


def dAcetylCoA_dt(AcCoA, Pyruvate, LCFA_CoA_mito, ATP_draw):

    return ( v_PDH(Pyruvate, AcCoA) + v_BetaOx(LCFA_CoA_mito) - v_CitrateProd(AcCoA) - v_ATP_draw(AcCoA, ATP_draw) )


def dCit_dt(Cit, AcCoA, Glc, ATP_draw):

    return ( v_CitrateProd(AcCoA) - v_ACL_ACC(Cit, Glc) - v_ATP_citrate(Cit, ATP_draw) )


def dMal_dt(Cit, Mal, Glc):

    return ( v_ACL_ACC(Cit, Glc) - v_FAS(Mal, Glc) )


def dTAG_dt(LCFA_CoA_cyto, Glc):

    return ( v_TAG(LCFA_CoA_cyto, Glc) )


# ------------------------------------------------------------
# Visualization helpers
# ------------------------------------------------------------

def compute_fluxes(x, inputs):

    """
    Compute all pathway fluxes used by the frontend.

    This is the single authoritative source
    for visualization fluxes.
    """

    (
        Glc_ext,
        Glc,
        Glc6P,
        Fru6P,
        Fru16P2,
        Pyruvate,
        AcCoA,
        Cit,
        LCFA_ext,
        LCFA_CoA_cyto,
        LCFA_CoA_mito,
        Mal,
        TAG
    ) = x

    GLUT4       = v_GLUT4(Glc_ext, Cit)
    HK          = v_HK(Glc)
    PGI         = v_PGI(Glc6P)
    Glycolysis  = v_LG(Fru16P2)
    PDH         = v_PDH(Pyruvate, AcCoA)
    CitrateProd = v_CitrateProd(AcCoA)
    ACL_ACC     = v_ACL_ACC(Cit, Glc)
    CD36        = v_CD36(LCFA_ext)
    CPT1        = v_CPT1(LCFA_CoA_cyto, Mal)
    BetaOx      = v_BetaOx(LCFA_CoA_mito)
    FAS         = v_FAS(Mal, Glc)
    TAG         = v_TAG(LCFA_CoA_cyto, Glc)

    return {
        "GLUT4": float(max(0.0, GLUT4)),
        "HK": float(max(0.0, HK)),
        "PGI": float(max(0.0, PGI)),
        "Glycolysis": float(max(0.0, Glycolysis)),
        "PDH": float(max(0.0, PDH)),
        "Citrate_prod": float(max(0.0, CitrateProd)),
        "ACL_ACC": float(max(0.0, ACL_ACC)),
        "CD36": float(max(0.0, CD36)),
        "CPT1": float(max(0.0, CPT1)),
        "BetaOx": float(max(0.0, BetaOx)),
        "FAS": float(max(0.0, FAS)),
        "Net_Cit": float(CitrateProd - ACL_ACC),
        "TAG": float(max(0.0, TAG))
    }




# ------------------------------------------------------------
# Canonical inhibition functions
# ------------------------------------------------------------

def inhibition_GLUT4(Cit):

    alpha = PARAMS["GLUT4"]["alpha_Cit"]

    return (alpha * Cit) / (1.0 + alpha * Cit)


def inhibition_PDH(AcCoA):

    alpha = PARAMS["PDH"]["alpha_AcCoA"]

    return (alpha * AcCoA) / (1.0 + alpha * AcCoA)


def inhibition_CPT1(Mal):

    alpha = PARAMS["CPT1"]["alpha_Mal"]

    return (alpha * Mal) / (1.0 + alpha * Mal)


def inhibition_PFK(Cit):

    alpha = PARAMS["PFK"]["alpha_Cit"]

    return (alpha * Cit) / (1.0 + alpha * Cit)


def inhibition_BetaOx(Mal):

    # currently a visualization proxy

    return ( Mal / (0.2 + Mal) )



def compute_inhibitions(state):

    """
    Frontend inhibition indicators.

    Returns normalized inhibition strengths
    in the range [0,1].
    """

    AcCoA = state[STATE_INDEX["AcCoA"]]
    Cit   = state[STATE_INDEX["Cit"]]
    Mal   = state[STATE_INDEX["Mal"]]

    return {
        "GLUT4": float(inhibition_GLUT4(Cit)),
        "PDH": float(inhibition_PDH(AcCoA)),
        "CPT1": float(inhibition_CPT1(Mal)),
        "PFK": float(inhibition_PFK(Cit)),
        "BetaOx": float(inhibition_BetaOx(Mal))
    }