# SPDX-FileCopyrightText: 2025-present The Bluemira Developers <https://github.com/Fusion-Power-Plant-Framework/bluemira>
#
# SPDX-License-Identifier: LGPL-2.1-or-later
"""References for matproplib library"""

FOKKENS_2003 = {
    "id": "fokkens2003",
    "type": "report",
    "author": [{"family": "Fokkens, J. H."}],
    "title": "Thermomechanical finite element analysis of the HCPB in-pile test element",
    "event_date": {"raw": "2003"},
    "annote": "NRG Report 21477/02.50560/P. Technical Report, TW0-TTBB-004-D1,",
}


CORATO_2016 = {
    "id": "corato2016",
    "type": "report",
    "author": [
        {
            "family": (
                "V. Corato, R. Bonifetto, P. Bruzzone, D. Ciazynski, M. Coleman, "
                "E. Gaio, R. Heller, B. Lacroix, M. Lewandowska, A. Maistrello, "
                "L. Muzzi, S. Nicollet, A. Nijhuis, F. Nunio, A. Panin, L. Savoldi"
                ", K. Sedlak, A. Torre, S. Turtu, R. Vallcorba, R. Wesche, "
                "L. Zani, R. Zanino"
            )
        }
    ],
    "title": "Common operating values for DEMO magnets design for 2016",
    "event_date": {"raw": "2016"},
    "annote": "MEMO for WPMAG-MCD-2.1, version 1.4, EFDA_D_2MMDTG",
    "url": "https://scipub.euro-fusion.org/wp-content/uploads/eurofusion/WPMAGREP16_16565_submitted.pdf",
}

FERRACIN_2022 = {
    "id": "ferracin2022",
    "type": "event",
    "author": [{"family": "Ferracin, P., Marchevsky, M, Todesco, E."}],
    "title": "Unit 9 and 10 Practical superconductors for accelerator magnets",
    "event_date": {"raw": "2022"},
    "annote": "Superconducting Accelerator Magnets, June 20 - July 1, 2022",
}

BAUER_2007 = {
    "id": "bauer2007",
    "type": "report",
    "author": [{"family": "Bauer, P., Rajainmaki, H., Salpietro, E."}],
    "title": "EFDA Material Data Compilation for Superconductor Simulation",
    "event_date": {"raw": "2007"},
    "annote": "EFDA CSU, Garching, 04/18/07",
}

SIMON_1992 = {
    "id": "simon1992",
    "type": "report",
    "author": [{"family": "Simon, J., Drexler, E. S., and Reed, R. P."}],
    "title": (
        "NIST Monograph 177, Properties of Copper and Copper Alloys at"
        " Cryogenic Temperatures"
    ),
    "event_date": {"raw": "1992"},
    "annote": "",
    "url": "https://nvlpubs.nist.gov/nistpubs/Legacy/MONO/nistmonograph177.pdf",
    "doi": "10.6028/NIST.MONO.177",
}

HUST_1984 = {
    "id": "hust1984",
    "type": "report",
    "author": [{"family": "Hust, J. G., and Lankford, A. B."}],
    "title": (
        "THERMAL CONDUCTIVITY OF ALUMINUM, COPPER, IRON, AND TUNGSTEN FOR "
        "TEMPERATURES FROM 1 K TO THE MELTING POINT"
    ),
    "event_date": {"raw": "1984"},
    "annote": "NBSIR 84-3007",
    "url": "https://www.govinfo.gov/content/pkg/GOVPUB-C13-5dca61206b094d8b3a54099ebcff1baa/pdf/GOVPUB-C13-5dca61206b094d8b3a54099ebcff1baa.pdf",
    "doi": "10.6028/NBS.IR.84-3007",
}


CHOONG_1975 = {
    "id": "choong1975",
    "type": "report",
    "author": [{"family": "Choong, S. K"}],
    "title": "Thermophysical Properties of Stainless Steels",
    "event_date": {"raw": "1975"},
    "annote": "",
    "url": "https://www.osti.gov/servlets/purl/4152287",
    "doi": "10.2172/4152287",
}


PLANSEE_2025 = {
    "id": "plansee_w_2025",
    "type": "report",
    "author": [{"organisation": "Plansee"}],
    "url": "https://www.plansee.com/download/?DOKNR=HPM-070-TD-025&DOKAR=QM1&DOKTL=100",
}

COOLPROP_7 = {
    "doi": "10.1021/ie4033999",
    "id": "coolprop_7",
    "type": "article",
    "journal": "Industrial & Engineering Chemistry Research",
    "author": [
        {
            "family": "Bell, Ian H. and Wronski, Jorrit and Quoilin, Sylvain"
            " and Lemort, Vincent"
        }
    ],
    "title": "Pure and Pseudo-pure Fluid Thermophysical Property Evaluation and the "
    "Open-Source Thermophysical Property Library CoolProp",
    "event_date": {"raw": "2014"},
    "url": "http://pubs.acs.org/doi/abs/10.1021/ie4033999",
}

_pnnl_loc = "[Pacific Northwest National Lab. (PNNL), Richland, WA (United States)]"
PNNL_COMPENDIUM = {
    "id": "pnnl_compendium",
    "doi": "10.2172/1782721",
    "type": "report",
    "author": [
        {"family": "Detwiler", "given": "Rebecca S. ", "suffix": _pnnl_loc},
        {
            "family": "McConn",
            "given": "Ronald J. ",
            "suffix": _pnnl_loc + "(ORCID:0000000268788805)",
        },
        {
            "family": "Grimes",
            "given": "Thomas F. ",
            "suffix": _pnnl_loc + "(ORCID:0000000257990274)",
        },
        {"family": "Upton", "given": "Scott A. ", "suffix": _pnnl_loc},
        {"family": "Engel,", "given": "Eric J. ", "suffix": _pnnl_loc},
    ],
    "url": "https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-15870Rev2.pdf",
}

MATLIB_2026 = {
    "id": "matlib2026",
    "doi": "10.2172/3387419",
    "type": "report",
    "author": [
        {"family": "Geelhood", "given": "Kenneth J."},
        {"family": "Luscher", "given": "Walter G."},
        {"family": "Goodson", "given": "Christine E."},
        {"family": "Wray", "given": "Dylan F."},
        {"family": "Corson", "given": "James"},
        {"family": "Whitman", "given": "Joshua J."},
    ],
    "title": "MatLib-1.2.2: Nuclear Material Properties Library",
    "event_date": {"raw": "2026"},
    "annote": "PNNL-39258",
    "url": "https://www.osti.gov/servlets/purl/3387419",
}

CHAPMAN_1976 = {
    "id": "chapman1976",
    "doi": "10.2172/7351903",
    "type": "report",
    "author": [{"family": "Chapman", "given": "R. H."}],
    "title": (
        "Characterization of Zircaloy-4 tubing procured for fuel cladding research"
        " programs"
    ),
    "event_date": {"raw": "1976"},
    "annote": "ORNL/NUREG/TM-29",
    "url": "https://www.osti.gov/servlets/purl/7351903",
}

BRINKMAN_1984 = {
    "id": "brinkman1984",
    "doi": "10.2172/707698",
    "type": "report",
    "author": [
        {"family": "Brinkman", "given": "C. R."},
        {"family": "Sikka", "given": "V. K."},
        {"family": "Booker", "given": "B. L. P."},
    ],
    "title": (
        "Optimized Specifications for Types 304 and 316 Stainless Steel in Long-Term"
        " High-Temperature Service Applications"
    ),
    "event_date": {"raw": "1984"},
    "annote": "ORNL-6005",
    "url": "https://www.osti.gov/servlets/purl/707698",
}

LEVINE_1967 = {
    "id": "levine1967",
    "doi": "10.2172/4267335",
    "type": "report",
    "author": [{"family": "Levine", "given": "P. J."}],
    "title": "Radiation effects on Inconel alloy 718",
    "event_date": {"raw": "1967"},
    "annote": "WANL-TME-1572",
    "url": "https://www.osti.gov/servlets/purl/4267335",
}

MUZYKA_1975 = {
    "id": "muzyka1975",
    "doi": "10.2172/5837725",
    "type": "report",
    "author": [{"family": "Muzyka", "given": "Donald R."}],
    "title": (
        "718 Alloy presentation, in: Status of technology of Alloy 718 for nuclear"
        " applications. Minutes of meeting, October 30, 1975"
    ),
    "event_date": {"raw": "1975"},
    "annote": "DOE/TIC-10240",
    "url": "https://www.osti.gov/servlets/purl/5837725",
}
