#!/usr/bin/env python3.12
"""
write_nlte.py -- write a FastSpec file of NLTE departure coefficients (HDF5, format nlte-1.0)

From Python, with departure coefficients computed by your own code:

    from write_nlte import write_nlte
    write_nlte('lines_nlte.h5', 'lines.zh5', 'model.krz',
               lines=[(1234, 0, 1), (1240, 0, 2)],    # (record, lower level, upper level)
               levels=[('Na', 1), ('Na', 1), ('Na', 1)],
               b=[b0, b1, b2],                        # one array per level
               abund={'Na': [-6.17, -5.67, -5.17]})   # optional abundance nodes

  lines   record of the line in the line list and its lower and upper level, as indices
          counted from 0 (the file stores them counted from 1)
  levels  element symbol and ionization stage (1 = neutral) of each level; both levels of a
          line must belong to the species of that line
  b       departure coefficients n_NLTE/n_LTE of each level on the layers of the model, from
          the top: shape (ndep,), or (nabu, ndep) with one row per abundance node of its element
  abund   ascending abundance nodes A_X = log10(N_X/N_tot) per element; an element without
          nodes gets a single node, its abundance in the model header, and its departure
          coefficients are used as given

The line list must be an atomic HDF5 list (.h5 or .zh5). The file belongs to this exact line
list and model atmosphere: record count, file size, temperatures and column masses are taken
from them. Lines not listed are computed in LTE. The format is described in README_HDF5.md.

Self-test from the command line: departure coefficients b = 1 for all lines of the given
elements, which must reproduce the LTE spectrum:

    python3.12 write_nlte.py --b1 Na,Mg lines.zh5 model.krz lines_b1.h5
"""
import argparse
import os
import sys

import h5py
import numpy as np

FORMAT_VERSION = 'nlte-1.0'
CHUNK = 262144
ELEMENTS = ('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn '
            'Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce '
            'Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn '
            'Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es').split()


def read_model(path):
    """Column mass, temperature and header abundances log10(N_X/N_tot) of a .krz model."""
    rows = open(path).read().replace(',', ' ').split('\n')
    ncol = 6 if 'SPHERICAL' in rows[1].upper() else 5
    vals, i = [], 3
    while len(vals) < 100:                       # 99 abundances and the number of layers
        vals += [float(x) for x in rows[i].replace('D', 'E').split()]
        i += 1
    abund, ntau = np.array(vals[:99]), int(vals[99])
    layers = []
    while len(layers) < ntau:                    # each layer starts on a new line
        if "'" in rows[i]:                       # depth-dependent abundances follow a quote
            layers.append([float(x) for x in rows[i][:rows[i].index("'")].split()][:ncol])
            i += 1
            continue
        tok = []
        while len(tok) < ncol:
            tok += [float(x) for x in rows[i].replace('D', 'E').split()]
            i += 1
        layers.append(tok[:ncol])
    layers = np.array(layers)
    alog = np.where(abund > 0, np.log10(np.where(abund > 0, abund, 1.0)), abund)
    return layers[:, 0], layers[:, 1], alog


def read_linelist(path):
    """Wavelengths, element symbols and ionization stages of an atomic HDF5 line list."""
    with h5py.File(path, 'r') as f:
        if 'Lines' not in f or 'EL' not in f['Lines']:
            sys.exit('write_nlte: %s is not an atomic HDF5 line list' % path)
        g = f['Lines']
        el = np.char.strip(np.char.decode(g['EL'][()].astype('S'), 'ascii'))
        return g['W'][()], el, g['ION'][()].astype(int)


def _attr(obj, name, value):
    """Attribute; strings fixed-length null-terminated ASCII."""
    if isinstance(value, str):
        raw = value.encode('ascii')
        tid = h5py.h5t.C_S1.copy()
        tid.set_size(len(raw) + 1)
        tid.set_strpad(h5py.h5t.STR_NULLTERM)
        tid.set_cset(h5py.h5t.CSET_ASCII)
        aid = h5py.h5a.create(obj.id, name.encode('ascii'), tid, h5py.h5s.create(h5py.h5s.SCALAR))
        try:
            aid.write(np.array(raw, dtype='S%d' % (len(raw) + 1)), mtype=tid)
        finally:
            aid.close()
    else:
        obj.attrs.create(name, value)


def _dset(group, name, data, unit):
    data = np.asarray(data)
    if data.dtype.kind == 'U':
        data = np.char.encode(data, 'ascii')
        data = data.astype('S%d' % max(data.dtype.itemsize, 1))
    if data.size > 1024 and data.dtype.kind != 'S':
        d = group.create_dataset(name, data=data, chunks=(min(len(data), CHUNK),) + data.shape[1:],
                                 shuffle=True, compression='gzip', compression_opts=4)
    else:
        d = group.create_dataset(name, data=data)
    _attr(d, 'UNIT', unit)


def write_nlte(output, linelist, model, lines, levels, b, abund=None):
    """Write the departure coefficients of `levels` for `lines` of `linelist` (see module doc)."""
    w, el, ion = read_linelist(linelist)
    rhox, temp, alog = read_model(model)
    ndep, nlev = len(rhox), len(levels)
    abund = {e.capitalize(): np.asarray(v, float) for e, v in (abund or {}).items()}
    levels = [(e.capitalize(), int(i)) for e, i in levels]
    if len(b) != nlev:
        sys.exit('write_nlte: %d levels but %d arrays of departure coefficients' % (nlev, len(b)))

    # elements in order of appearance, with their abundance nodes
    elems = list(dict.fromkeys(e for e, _ in levels))
    nodes = []
    for e in elems:
        if e not in ELEMENTS:
            sys.exit('write_nlte: unknown element %s' % e)
        a = abund.get(e, np.array([alog[ELEMENTS.index(e)]]))
        if np.any(np.diff(a) <= 0):
            sys.exit('write_nlte: abundance nodes of %s not ascending' % e)
        nodes.append(a)

    # one row of B per level and abundance node
    rows, irow = [], []
    for l, (e, _) in enumerate(levels):
        bl = np.atleast_2d(np.asarray(b[l], float))
        nabu = len(nodes[elems.index(e)])
        if bl.shape != (nabu, ndep):
            sys.exit('write_nlte: level %d: departure coefficients of shape %s, expected %s'
                     % (l, bl.shape, (nabu, ndep)))
        if not np.all(np.isfinite(bl)) or np.any(bl <= 0):
            sys.exit('write_nlte: level %d: departure coefficients must be positive' % l)
        irow.append(sum(len(r) for r in rows) + 1)
        rows.append(bl)

    # lines in ascending record order, checked against the line list
    lines = sorted((int(r), int(lo), int(up)) for r, lo, up in lines)
    rec = np.array([r for r, _, _ in lines])
    if len(set(rec)) != len(rec):
        sys.exit('write_nlte: a line is listed more than once')
    for r, lo, up in lines:
        if not 0 <= r < len(w):
            sys.exit('write_nlte: record %d outside the line list (%d lines)' % (r, len(w)))
        if lo == up or not (0 <= lo < nlev and 0 <= up < nlev):
            sys.exit('write_nlte: record %d: invalid levels %d, %d' % (r, lo, up))
        for k in (lo, up):
            if levels[k] != (el[r], ion[r]):
                sys.exit('write_nlte: record %d is %s %d, level %d is %s %d'
                         % (r, el[r], ion[r], k, *levels[k]))

    with h5py.File(output, 'w') as h:
        g = h.create_group('NLTE')
        for name, val in (('FORMAT_VERSION', FORMAT_VERSION),
                          ('NLINE', np.int32(len(lines))), ('NLEV', np.int32(nlev)),
                          ('NROW', np.int32(sum(len(r) for r in rows))), ('NDEP', np.int32(ndep)),
                          ('NELEM', np.int32(len(elems))),
                          ('AFE_MODEL', float(alog[ELEMENTS.index('Fe')])),
                          ('LINELIST', os.path.basename(linelist)),
                          ('LINELIST_NL', np.int32(len(w))),
                          ('LINELIST_SIZE', np.int64(os.path.getsize(linelist)))):
            _attr(g, name, val)
        _dset(g, 'LINE', (rec + 1).astype(np.int32), 'record number in the line list (1-based)')
        _dset(g, 'W', w[rec], 'Angstrom (as in the line list)')
        _dset(g, 'LLO', np.array([lo + 1 for _, lo, _ in lines], np.int32),
              'lower level (1-based index into the levels)')
        _dset(g, 'LUP', np.array([up + 1 for _, _, up in lines], np.int32),
              'upper level (1-based index into the levels)')
        _dset(g, 'IELEM', np.array([elems.index(e) + 1 for e, _ in levels], np.int32),
              'element (1-based index into ELEMENT)')
        _dset(g, 'IROW', np.array(irow, np.int32),
              'first row of the level in B (1-based); NABU(IELEM) rows, one per abundance node')
        _dset(g, 'EL', [e for e, _ in levels], 'element symbol')
        _dset(g, 'ION', np.array([i for _, i in levels], np.int16), 'ionization stage (1 = neutral)')
        _dset(g, 'ELEMENT', elems, 'element symbol')
        _dset(g, 'NABU', np.array([len(a) for a in nodes], np.int32), 'number of abundance nodes')
        _dset(g, 'IABU', np.array(np.cumsum([0] + [len(a) for a in nodes[:-1]]) + 1, np.int32),
              'first abundance node of the element in ABU (1-based)')
        _dset(g, 'ABUND_MODEL', np.array([alog[ELEMENTS.index(e)] for e in elems]),
              'A_X = log(N_X/N_tot) of the model header')
        _dset(g, 'ABU', np.concatenate(nodes),
              'abundance nodes A_X = log(N_X/N_tot), ascending within each element')
        _dset(g, 'B', np.concatenate(rows).astype(np.float32),
              'departure coefficient n_NLTE/n_LTE, (NROW, NDEP); row IROW(l)+a-1: level l, node a')
        _dset(g, 'RHOX', rhox, 'g cm^-2 (model column mass)')
        _dset(g, 'TEMP', temp, 'K (model temperature)')
    print('wrote %s: %d lines, %d levels, %d elements, %d layers'
          % (output, len(lines), nlev, len(elems), ndep))


def main(argv=None):
    p = argparse.ArgumentParser(
        description='Write a FastSpec NLTE file with departure coefficients b = 1 for all lines of '
                    'the given elements (self-test: the spectrum must equal LTE). For your own '
                    'departure coefficients call write_nlte() from Python.')
    p.add_argument('--b1', required=True, metavar='EL[,EL...]',
                   help='elements whose lines get b = 1, e.g. Na,Mg')
    p.add_argument('linelist', help='atomic HDF5 line list (.h5 or .zh5)')
    p.add_argument('model', help='model atmosphere (.krz)')
    p.add_argument('output', help='output HDF5 file')
    p.add_argument('-wmin', type=float, default=None, help='only lines with wavelength >= WL (A)')
    p.add_argument('-wmax', type=float, default=None, help='only lines with wavelength <= WL (A)')
    a = p.parse_args(argv)
    if os.path.abspath(a.output) == os.path.abspath(a.linelist):
        sys.exit('write_nlte: output would overwrite the line list')

    w, el, ion = read_linelist(a.linelist)
    ndep = len(read_model(a.model)[0])
    want = {e.strip().capitalize() for e in a.b1.split(',')}
    sel = np.isin(el, list(want))
    if a.wmin is not None:
        sel &= w >= a.wmin
    if a.wmax is not None:
        sel &= w <= a.wmax
    rec = np.flatnonzero(sel)
    if len(rec) == 0:
        sys.exit('write_nlte: no lines of %s in %s' % (a.b1, a.linelist))
    levels = [lev for r in rec for lev in ((el[r], ion[r]), (el[r], ion[r]))]
    lines = [(r, 2 * k, 2 * k + 1) for k, r in enumerate(rec)]
    write_nlte(a.output, a.linelist, a.model, lines, levels, [np.ones(ndep)] * len(levels))


if __name__ == '__main__':
    main()
