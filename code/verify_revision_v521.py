"""Expose projection roundoff and intermediate-coefficient underflow.

No changes to the reference kernel: this revision delimits its reliability.
Large recorded errors are diagnostic findings, not failed theoretical claims.
High-precision references use exactly the supplied binary64 field inputs.
"""
from pathlib import Path
import csv
import json
import math
import platform

import mpmath as mp
import numpy as np

from stable_resolvent import apply_resolvent, resolvent_coefficients

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results'
OUT.mkdir(exist_ok=True)
settings = json.loads((ROOT / 'inputs/revision_v521.json').read_text())
mp.mp.dps = settings['precision_decimal_digits']


def csv_out(name, rows):
    with (OUT / name).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


# Exact active-plane model: a=b=s=U=1, h=z1+sin(z2), u=tanh(y),
# state (2*pi,2*pi,0). It has v=(1,1), F=(2*pi,2*pi,0), S=sqrt(2)<2b.
# Inputs below are the binary64 roundings of these analytic values.
# Nonzero inactive fractions are additional kernel-input perturbations, not
# claims that these perturbed inputs are generated at that same model state.
z = 2 * math.pi
k = np.array([.5, .5])
K = mp.matrix([[0, 0, mp.mpf('.5')], [0, 0, mp.mpf('.5')],
               [-mp.mpf('.5'), -mp.mpf('.5'), 0]])
projection = []
max_reference_solve_discrepancy = mp.mpf(0)
for fraction in settings['inactive_fractions']:
    f = np.array([z * (1 + fraction), z * (1 - fraction), 0.])
    fm = mp.matrix([mp.mpf(float(x)) for x in f])
    p = (fm[0] + fm[1]) / 2
    d = (fm[0] - fm[1]) / 2
    for theta in settings['projection_strengths']:
        tm = mp.mpf(float(theta))
        denominator = 1 + tm * tm / 2
        reference = mp.matrix([d + p / denominator, -d + p / denominator,
                               tm * p / denominator])
        # Independent full linear solve checks the closed-form reference.
        solved = mp.lu_solve(mp.eye(3) + tm * K, fm)
        discrepancy = mp.norm(solved - reference) / mp.norm(reference)
        max_reference_solve_discrepancy = max(max_reference_solve_discrepancy,
                                             discrepancy)
        assert discrepancy < mp.mpf('1e-180')
        computed = apply_resolvent(f, k, float(theta))
        assert np.all(np.isfinite(computed))
        computed_mp = mp.matrix([mp.mpf(float(x)) for x in computed])
        error = mp.norm(computed_mp - reference) / mp.norm(reference)
        projection.append({
            'theta': theta, 'inactive_fraction': fraction,
            'computed_z1': float(computed[0]), 'computed_z2': float(computed[1]),
            'computed_y': float(computed[2]),
            'reference_z1': mp.nstr(reference[0], 40),
            'reference_z2': mp.nstr(reference[1], 40),
            'reference_y': mp.nstr(reference[2], 40),
            'relative_vector_norm_error': float(error),
            'reference_linear_solve_discrepancy': mp.nstr(discrepancy, 8),
        })

underflow = []
for case in settings['underflow_cases']:
    theta = float(case['theta'])
    field = float(case['field_component'])
    tm, fm = mp.mpf(theta), mp.mpf(field)
    c0, c1 = resolvent_coefficients(theta, 1.)
    computed = apply_resolvent([field, 0.], [1.], theta)
    exact_coefficient = 1 / (1 + tm * tm)
    reference_z = fm * exact_coefficient
    reference_y = tm * reference_z
    # This order retains the illustrative z contribution; it is not a new
    # evaluator or a guarantee for arbitrary inputs, sums or projections.
    reordered_product = ((field / theta) / theta) / (1 + (1 / theta)**2)
    assert math.isfinite(float(reference_z)) and float(reference_z) > 0
    assert math.isfinite(reordered_product) and reordered_product > 0
    if theta >= 1e200:
        assert c0 == 0 and computed[0] == 0
    underflow.append({
        'theta': theta, 'field_component': field,
        'computed_c0': c0, 'reference_c0': mp.nstr(exact_coefficient, 40),
        'computed_z': float(computed[0]), 'reference_z': mp.nstr(reference_z, 40),
        'computed_y': float(computed[1]), 'reference_y': mp.nstr(reference_y, 40),
        'component_relative_error': float(abs(mp.mpf(float(computed[0])) / reference_z - 1)),
        'illustrative_reordered_product': reordered_product,
        'final_reference_z_is_normal': bool(float(reference_z) >= np.finfo(float).tiny),
        'coefficient_rounded_to_zero': c0 == 0,
    })

witness = next(row for row in projection if row['theta'] == 1e16 and
               row['inactive_fraction'] == 0)
result = {
    'version': settings['version'], 'python': platform.python_version(),
    'numpy': np.__version__, 'mpmath': mp.__version__,
    'precision_decimal_digits': mp.mp.dps, 'projection_cases': len(projection),
    'underflow_cases': len(underflow), 'projection_witness': witness,
    'max_projection_relative_vector_norm_error': max(row['relative_vector_norm_error']
                                                     for row in projection),
    'max_reference_linear_solve_discrepancy': mp.nstr(max_reference_solve_discrepancy, 12),
    'intermediate_underflow_witness': underflow[1],
    'interpretation': 'Large errors are exposed limitations. No all-input normwise or componentwise accuracy claim. The Euler energy guards do not certify kernel evaluation accuracy.',
}
csv_out('revision_v521_projection.csv', projection)
csv_out('revision_v521_coefficient_underflow.csv', underflow)
(OUT / 'revision_v521.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
print(json.dumps(result, indent=2))
