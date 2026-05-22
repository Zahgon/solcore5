from scipy.optimize import bisect
from numpy import sqrt, log, pi, linspace, array, ones
from solcore import convert, asUnit
from solcore import ParameterSystem
from solcore.science_tracker import science_reference


# Zero stress criterion from:
# Ekins-Daukes et al. Strain-balanced Criteria for Multiple Quantum Well Structures and Its
# Signature in X-ray Rocking Curves. Crystal growth & design (2002) vol. 2 (4) pp. 287-292

# Critical Thickness from:
# Matthews, J., & Blakeslee, A. (1974). Defects in epitaxial multilayers: I. Misfit dislocations.
# Journal of Crystal Growth, 27, 118-125.


def optimise(well_material, well_thickness, well_fraction, barrier_material, barrier_thickness, barrier_fraction,
        lattice_material, lattice_material_fraction=0, parameter_to_optimise="well_thickness", T=300):
    """ This can't handle sol-core materials yet. Needs layers."""
    pass


def critical_thickness(layer_material="GaInAs", lattice_material="GaAs", layer_fraction=0, lattice_fraction=None, T=300,
                       during_growth=True, final_unit="m", bowed_material="In"):
    science_reference("critical thickness",
                      "Matthews, J., & Blakeslee, A. (1974). Defects in epitaxial multilayers: I. Misfit dislocations. "
                      "Journal of Crystal Growth, 27, 118-125.")
    get_vurgaftman_parameter = ParameterSystem().get_parameter

    other_params = {
        "T": T,
        bowed_material: layer_fraction,
    }
    c11 = get_vurgaftman_parameter(layer_material, "c11", **other_params)
    c12 = get_vurgaftman_parameter(layer_material, "c12", **other_params)
    a = get_vurgaftman_parameter(layer_material, "lattice_constant", **other_params)
    a_lattice = get_vurgaftman_parameter(lattice_material, "lattice_constant", **other_params)

    b = array(a / sqrt(2))
    v = array(abs(c12 / (c11 + c12)))
    f = array(abs(a / a_lattice - 1))

    longest = max([each.size for each in [v, b, f]])

    if longest != 1:
        if b.size != longest:
            assert b.size == 1, "array arguments do not match length"
            b = ones(longest) * b
        if v.size != longest:
            assert v.size == 1, "array arguments do not match length"
            v = ones(longest) * v
        if f.size != longest:
            assert f.size == 1, "array arguments do not match length"
            f = ones(longest) * f
    else:
        v, b, f = [v], [b], [f]

    result = []
    for vi, fi, bi in zip(v, f, b):
        roots_at_soln = lambda hc_over_b: (hc_over_b) / (log(hc_over_b) + 1) - (1 - vi / 4) / (
            fi * pi * (1 + vi))  # matthews & blakeslee
        try:
            hc = bisect(roots_at_soln, 1e-10, 1e10) * bi
        except ValueError:
            raise ValueError("Critical thickness infinite?")

        result.append(convert(hc / 4, "Ang", final_unit)) if during_growth else result.append(
            convert(hc, "Ang", final_unit))
    return array(result)


if __name__ == "__main__":
    T = linspace(300, 1000, 10)
    from solcore.graphing import *

    result = critical_thickness(layer_material="GaInAs", lattice_material="GaAs", layer_fraction=0.24, T=T,
                                final_unit="nm")
    g = Graph(
        GraphData(T, asUnit(result, 'nm'), label="Matthews-Blakeslee $\\frac{h_c}{4}$"),  # , "-", 1,"red"),
        # yscale="log", 
        # xlim=(0.03,0.53), 
        # ylim=(1,1000), 
        xlabel="Temperature (K)",
        ylabel="Critical Thickness (nm)",
        # grid=True,
        title="InGaAs critical thickness"
        # labels = ([(x_at_024,y_at_024,"x=0.24, $\\frac{h_c}{4}$=%.2fnm"%y_at_024)])
    )
    g.draw()
    T = 300
    x = linspace(0, 1, 100)[1:]
    result = critical_thickness(layer_material="GaInAs", lattice_material="GaAs", layer_fraction=x, T=T,
                                final_unit="nm")
    print(result)
    g = Graph(
        GraphData(x, asUnit(result, 'nm'), label="Matthews-Blakeslee $\\frac{h_c}{4}$"),
        # (f[0], f[1], "Previous calculation", "-g")
        # yscale="log",
        # size="4 square",
        # figsize=(4, 8),
        xlim=(0.03, 0.53),
        ylim=(0, 10),
        xlabel="Indium Fraction",
        ylabel="Critical Thickness (nm)",
        # grid=True,
        title="InGaAs critical thickness"
        # labels = ([(x_at_024,y_at_024,"x=0.24, $\\frac{h_c}{4}$=%.2fnm"%y_at_024)])
    )
    g.draw()
