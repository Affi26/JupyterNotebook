# Kinetic parameter tuning

## GLUT4

Kinetic parameters $K_m$ and $V_{max}$ for GLUT4 are estimated based on Table 1 from
*[Taylor, L. P. and Holman, G. D. (1981) Biochim. Biophys. Acta 642, 325-335.]*.

The results in Table 1 suggest reasonable values to be:
$$
K_m = 5.0 \text{ mM} \\
V_{max} = 1.0 \text{ mM/s}
$$

## HK (Hexokinase)

Kinetic parameters $K_m$ and $V_{max}$ for GLUT4 are estimated based on Table 8 from
*[Cloutier, M., Bolger, F. B., Lowry, J. P., & Wellstead, P. (2009). Journal of computational neuroscience, 27(3), 391-414.]*
as well as other sources.

The results from this paper and other sources suggest reasonable values to be:
$$
K_m = 0.1 \text{ mM} \\
V_{max} = 0.5 \text{ mM/s}
$$

## PGI

Kinetic parameters $K_m$ and $V_{max}$ for PGI are estimated from
*[Zera, A. J. (1987). Molecular biology and evolution, 4(3), 266-285.]*.

Reasonable values are suggested as:
$$
K_m = 0.2 \text{ mM} \\
V_{max} = 0.2 \text{ mM/s}
$$

## PFK

Kinetic parameters $K_m$ and $V_{max}$ for PFK are estimated from
*[Moreno‐Sánchez, R., Marín‐Hernández, A., Gallardo‐Pérez, J. C., Quezada, H., Encalada, R., Rodríguez‐Enríquez, S., & Saavedra, E. (2012). Journal of cellular biochemistry, 113(5), 1692-1703.]*.

The results suggest reasonable values to be:
$$
K_m = 6 \text{ mM} \\
V_{max} = 0.1 \text{ mM/s}
$$

## Lower glycolysis

This includes steps from Fru-1,6-P$_2$ to Pyruvate, so this will use a rough approximation of the lumped parameters:
$$
K_m = 0.5 \text{ mM} \\
V_{max} = 0.5 \text{ mM/s}
$$

## PDH

Kinetic parameters for PDH are estimated from
*[Paxton, R., Scislowski, P. W., Davis, E. J., & Harris, R. A. (1986). Biochemical Journal, 234(2), 295-303.]*.

Results suggest reasonable values to be:
$$
K_m = 0.05 \text{ mM} \\
V_{max} = 1.0 \text{ mM/s}
$$

## CD36

Kinetic parameters for CD36 are estimated from
*[Ho, S. Y., & Storch, J. (2001). American Journal of Physiology-Cell Physiology, 281(4), C1106-C1117.]*.

Results suggest reasonable values to be:
$$
K_m = 0.0001 \text{ mM} \\
V_{max} = 0.01 \text{ mM/s}
$$

## CPT-1

Kinetic parameters for CPT-1 are estimated from
*[Lopez-Vinas, E., Bentebibel, A., Gurunathan, C., Morillas, M., de Arriaga, D., Serra, D., ... & Gomez-Puertas, P. (2007). Journal of Biological Chemistry, 282(25), 18212-18224.]*.

Results suggest reasonable values to be:
$$
K_m = 0.007 \text{ mM} \\
V_{max} = 0.05 \text{ mM/s}
$$

## $\beta$-oxidation

This is a lump step and is estimated as:
$$
K_m = 0.05 \text{ mM} \\
V_{max} = 0.01 \text{ mM/s}
$$

## ACC+ACL

ACC:
*[Mohammad, S. G., Ali, S. J., & Saifullah, P. H. (2020, November). IOP Conference Series: Materials Science and Engineering (Vol. 928, No. 5, p. 052026). IOP Publishing.]*.

ACL:
*[Potapova, Irina A.; El-Maghrabi, M. Raafat; Doronin, Sergey V.; Benjamin, William B. . (2000). Biochemistry, 39(5)]*.

This is a lump step and is estimated as:
$$
K_m = 0.4 \text{ mM} \\
V_{max} = 0.4 \text{ mM/s}
$$

## FAS

Kinetic parameters for FAS are estimated from
*[Foko Kuate, C. A., Ebenhöh, O., Bakker, B. M., & Raguin, A. (2023). Bioscience Reports, 43(7), BSR20222496.]*.

Results suggest reasonable values to be:
$$
K_m = 0.006 \text{ mM} \\
V_{max} = 0.1 \text{ mM/s}
$$