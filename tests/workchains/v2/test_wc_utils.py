import numpy as np
import pytest
from aiida import orm
from aiida.common.extendeddicts import AttributeDict
from ase.build import bulk

import aiida_vasp.workchains.v2.bands as bands_mod
from aiida_vasp.utils.workchains import site_magnetization_to_magmom
from aiida_vasp.workchains.v2.bands import (
    _group_magmoms_for_symmetry,
    _requires_vasp_kpoints_for_soc,
)
from aiida_vasp.workchains.v2.bands import _magmom_list_to_incar as bands_magmom_list_to_incar
from aiida_vasp.workchains.v2.relax import VaspRelaxWorkChain, _magmom_list_to_incar, get_maximum_force


def test_get_maximum_forces():
    """Test the get maximum forces function"""

    forces = np.array([[0.1, 0.2, 0.3], [-0.1, -0.2, -0.3], [1.0, 1.0, 1.0], [-0.4, -0.5, -0.6], [0.0, 0.0, 0.0]])

    assert pytest.approx(get_maximum_force(forces)) == np.sqrt(3)
    # with mask
    mask = np.array(
        [
            [True, True, True],
            [True, True, True],
            [False, True, True],
            [True, True, True],
            [True, True, True],
        ]
    )
    assert get_maximum_force(forces, mask) == pytest.approx(np.sqrt(0.4**2 + 0.5**2 + 0.6**2), rel=1e-6, abs=1e-8)


def test_check_shape_convergence_uses_angle_threshold():
    """A pure angle change above the angle threshold should not be marked converged."""
    workchain = object.__new__(VaspRelaxWorkChain)
    object.__setattr__(
        workchain,
        '_context',
        AttributeDict(
            {
                'relax_settings': AttributeDict(
                    {
                        'convergence_shape_angles': 0.1,
                        'convergence_shape_lengths': 0.01,
                    }
                )
            }
        ),
    )
    workchain.report = lambda *args, **kwargs: None
    workchain.is_verbose = lambda: False

    delta = AttributeDict({'cell_lengths': np.array([0.0, 0.0, 0.0]), 'cell_angles': np.array([0.2, 0.0, 0.0])})

    assert workchain.check_shape_convergence(delta) is False


def _site_magnetization_output(site_moments):
    """Build a ``site_magnetization`` output dict from per-axis site moments."""
    sphere = {}
    for axis in 'xyz':
        sphere[axis] = {
            'site_moment': {str(i + 1): {'tot': value} for i, value in enumerate(site_moments.get(axis, []))}
        }
    return {'site_magnetization': {'sphere': sphere}}


def test_site_magnetization_to_magmom_collinear():
    """Single populated axis returns scalar magmoms per site."""
    output = _site_magnetization_output({'x': [0.505, 2.866]})
    assert site_magnetization_to_magmom(output) == [0.505, 2.866]


def test_site_magnetization_to_magmom_noncollinear():
    """Three populated axes return one 3-tuple per site."""
    output = _site_magnetization_output({'x': [0.5, 1.5], 'y': [0.0, 0.0], 'z': [-0.5, 1.5]})
    assert site_magnetization_to_magmom(output) == [(0.5, 0.0, -0.5), (1.5, 0.0, 1.5)]


def test_site_magnetization_to_magmom_two_axes():
    """A missing middle axis is filled with zeros."""
    output = _site_magnetization_output({'x': [0.5, 1.5], 'z': [-0.5, 1.5]})
    assert site_magnetization_to_magmom(output) == [(0.5, 0.0, -0.5), (1.5, 0.0, 1.5)]


def test_site_magnetization_to_magmom_no_axes_raises():
    """No populated axis raises a clear error."""
    with pytest.raises(ValueError):
        site_magnetization_to_magmom({'site_magnetization': {'sphere': {'x': {'site_moment': {}}}}})


def test_relax_magmom_list_to_incar():
    """The relax workchain flattens mixed scalar/vector magmoms into an INCAR string."""
    assert _magmom_list_to_incar([2.0, -2.0]) == '2.0 -2.0'
    assert _magmom_list_to_incar([[2.0, 0.0, 0.0], [-2.0, 0.0, 0.0]]) == '2.0 0.0 0.0 -2.0 0.0 0.0'
    assert _magmom_list_to_incar([2.0, (1.0, 0.0, 0.0)]) == '2.0 1.0 0.0 0.0'


def test_bands_magmom_list_to_incar():
    """The bands workchain flattens mixed scalar/vector magmoms into an INCAR string."""
    assert bands_magmom_list_to_incar([2.0, -2.0]) == '2.0 -2.0'
    assert bands_magmom_list_to_incar([(2.0, 0.0, 0.0), (-2.0, 0.0, 0.0)]) == '2.0 0.0 0.0 -2.0 0.0 0.0'


def test_group_magmoms_for_symmetry():
    """Flat and nested vector moments become hashable per-site tuples."""
    expected = [(2.0, 0.0, 0.0), (-2.0, 0.0, 0.0)]
    assert _group_magmoms_for_symmetry([[2.0, 0.0, 0.0], [-2.0, 0.0, 0.0]], 2, True) == expected
    assert _group_magmoms_for_symmetry('2.0 0.0 0.0 -2.0 0.0 0.0', 2, True) == [
        ('2.0', '0.0', '0.0'),
        ('-2.0', '0.0', '0.0'),
    ]


def test_requires_vasp_kpoints_for_soc():
    """SOC bypasses spglib only when symmetry reduction is enabled."""
    assert _requires_vasp_kpoints_for_soc({'lsorbit': True}) is True
    assert _requires_vasp_kpoints_for_soc({'lsorbit': True, 'isym': 0}) is False
    assert _requires_vasp_kpoints_for_soc({'lnoncollinear': True}) is False


@pytest.mark.parametrize(
    ('dos_inputs', 'expected_nodes'),
    [
        ({}, ['dos', 'bands']),
        ({'kpoints_spacing': 0.2}, ['dos']),
        (
            {'settings': {'parser_settings': {'include_node': ['projectors']}}},
            ['projectors', 'dos'],
        ),
    ],
)
def test_vasp_bands_run_dos_enforces_dos_include_node(aiida_profile_clean, monkeypatch, dos_inputs, expected_nodes):
    """``VaspBandsWorkChain.run_bands_dos`` always requests the ``dos`` output node."""
    structure = orm.StructureData(ase=bulk('Si', 'diamond', 5.43))
    submitted = []

    workchain = object.__new__(bands_mod.VaspBandsWorkChain)
    ctx_inputs = {
        'band_settings': {'only_dos': True, 'run_dos': True, 'dos_kpoints_distance': 0.2},
        'scf': {'parameters': orm.Dict(dict={'incar': {'encut': 300}}), 'metadata': AttributeDict()},
    }
    if dos_inputs:
        dos_ns = AttributeDict(dos_inputs)
        if 'settings' in dos_ns:
            dos_ns['settings'] = orm.Dict(dict=dos_ns['settings'])
        ctx_inputs['dos'] = dos_ns

    object.__setattr__(workchain, '_parsed_inputs', AttributeDict(ctx_inputs))
    object.__setattr__(
        workchain,
        '_context',
        AttributeDict({'current_structure': structure, 'restart_folder': 'fake_remote', 'chgcar': None}),
    )
    workchain.report = lambda *args, **kwargs: None
    workchain.get_appended_label = lambda suffix: suffix
    workchain.to_context = lambda **kwargs: kwargs
    workchain.submit = lambda cls, **kw: submitted.append(kw) or f'mock_node_{len(submitted)}'

    def _exposed_inputs(cls, namespace):
        if namespace == 'scf':
            return AttributeDict({'parameters': orm.Dict(dict={'incar': {'encut': 300}}), 'metadata': AttributeDict()})
        return AttributeDict(ctx_inputs.get(namespace, {}))

    workchain.exposed_inputs = _exposed_inputs
    monkeypatch.setattr(bands_mod, 'WorkflowFactory', lambda _name: object)

    workchain.run_bands_dos()

    assert len(submitted) == 1
    settings_dict = submitted[0]['settings'].get_dict()
    assert settings_dict['parser_settings']['include_node'] == expected_nodes
