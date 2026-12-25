"""Dataclass ``to_dict`` / ``from_dict`` driven by the fields themselves.

Shared by Modeling populations, Carbon fit regions and Fractals configs.
Moved out of ``core/modeling.py`` in December 2026 (review section F) so that
Carbon and Fractals no longer import a private class from another tool;
``pyirena.core.modeling._SerialisableDataclass`` remains as an alias.
"""

from dataclasses import fields as dataclass_fields

import numpy as np


def _jsonify(value):
    """Plain-Python form of a value, for JSON and HDF5.

    Tuples become lists (JSON has no tuple and would not give one back), numpy
    scalars become Python numbers (``json`` refuses them outright), and both
    conversions recurse into the nested dicts a population uses for its
    parameters.
    """
    if isinstance(value, tuple):
        return [_jsonify(v) for v in value]
    if isinstance(value, list):
        return [_jsonify(v) for v in value]
    if isinstance(value, dict):
        return {str(k): _jsonify(v) for k, v in value.items()}
    if isinstance(value, np.generic):
        return value.item()
    return value


def _restore(value, default):
    """Undo :func:`_jsonify` for one field, guided by the field's default.

    The default says what shape the field is meant to have: a tuple default
    means bounds and the two-element list from JSON has to become a tuple
    again, because the fitter unpacks them.  A dict default whose own values
    are tuples (``dist_params_limits`` and friends) gets the same treatment one
    level down.
    """
    if isinstance(default, tuple) and isinstance(value, (list, tuple)):
        return tuple(value)
    if isinstance(default, dict) and isinstance(value, dict):
        out = {}
        for key, item in value.items():
            proto = next(iter(default.values()), None)
            out[key] = (tuple(item)
                        if isinstance(proto, tuple) and isinstance(item, (list, tuple))
                        else item)
        return out
    return value


class SerialisableDataclass:
    """``to_dict`` / ``from_dict`` driven by the dataclass fields themselves.

    Modeling has six population types, each with fifteen-odd fields; writing
    the two conversions out per type is how the io layer ended up with six
    branches in each direction that had to be kept in step by hand.  Walking
    ``dataclasses.fields()`` instead means a new field is serialised the moment
    it is declared, and an unknown key in an old file is ignored rather than
    raising.
    """

    def to_dict(self) -> dict:
        """This object's fields as a plain, JSON-serialisable dict."""
        return {f.name: _jsonify(getattr(self, f.name)) for f in dataclass_fields(self)}

    @classmethod
    def from_dict(cls, d: dict):
        """Rebuild from :meth:`to_dict`; every missing field takes its default."""
        obj = cls()
        for f in dataclass_fields(cls):
            if d and f.name in d and d[f.name] is not None:
                setattr(obj, f.name, _restore(d[f.name], getattr(obj, f.name)))
        return obj
