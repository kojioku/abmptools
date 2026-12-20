"""PDB座標ファイルからABINIT-MP入力ファイル（AJF）を生成するCLIツール。

フラグメント分割、計算条件（基底関数、手法、溶媒和など）を指定してAJFファイルを出力する。
"""
import ast
import abmptools as ampt
import os
import argparse
import sys
from abmptools import ajf2inp

def get_args():
    """コマンドライン引数を解析する。"""
    parser = argparse.ArgumentParser(
                prog='generateajf.py', # program name
                usage='python generateajf.py -i xxx.pdb', # program usage
                description='generate ABNITMP input file (ajf)',
                epilog='end',
                add_help=True,
                )

    # add args
    parser.add_argument('-i', '--incoord',
                        help='coordinate file (pdb)',
                        # nargs='*',
                        # action='append',
                        required=True)

    parser.add_argument('-pb', '--solvation',
                        help='parameter file',
                        action='store_true')

    parser.add_argument('-th', '--thicnv',
                        help='threshold',
                        type=float,
                        default=1.0E-5
                        )

    parser.add_argument('-arad', '--atmrad',
                        help='atmrad',
                        default='delphi'
                        )

    parser.add_argument('-ajfv', '--ajfversion',
                        help='ajf version (default rev23; with --target, '
                             'the version that target needs)',
                        default=None
                        )

    parser.add_argument('-t', '--target',
                        help='also write a .inp that this ABINIT-MP version '
                             'reads as it is (no mkinp step): '
                             + ', '.join(ajf2inp.TARGETS)
                             + '. See python -m abmptools.ajf2inp --list',
                        choices=list(ajf2inp.TARGETS),
                        default=None
                        )

    parser.add_argument('-pc', '--pointcharge',
                        help='treat residue RES as a point charge CHARGE '
                             "(PointCharge='RES=CHARGE'; also adds "
                             "Rsolv RES=0.0). Repeatable",
                        nargs=2,
                        metavar=('RES', 'CHARGE'),
                        action='append',
                        )

    parser.add_argument('-np', '--npro',
                        help='ajf version',
                        type=int,
                        default=4
                        )

    parser.add_argument('-nopieda', '--nopieda',
                        help='pieda',
                        action='store_false'
                        )

    parser.add_argument('-cmm', '--cmm',
                        help='cmm',
                        action='store_true'
                        )

    parser.add_argument('-nocpf', '--nocpf',
                        help='cpfflag',
                        action='store_false'
                        )

    parser.add_argument('-cpfv', '--cpfver',
                        help='cpf version',
                        default=23
                        )

    parser.add_argument('-basis', '--basisset',
                        help='basis',
                        default='6-31G*',
                        )

    parser.add_argument('-m', '--method',
                        help='method',
                        default='MP2',
                        )

    parser.add_argument('-ml', '--mldat',
                        help='mldat flag',
                        action='store_true'
                        )

    parser.add_argument('-mll', '--mllimit',
                        help='mldat fraglimit',
                        type=int,
                        default=0
                        )

    parser.add_argument('-disp', '--disp',
                        help="enable Local Response Dispersion (&LRD DISP='ON'); "
                             "splits DI into DI(LRD) and Erest in the PIEDA table",
                        action='store_true')

    parser.add_argument('-esresp', '--es_resp',
                        help="add the RESP-charge electrostatic column to PIEDA "
                             "(&ANALYSIS ES_RESP='YES'); needs -rp and Ver.2 Rev.8",
                        action='store_true')

    # WriteMLdata='wstr-1E08_HIS_ES.new2.cmm5.mldat'
    # MLfraglimit=921

    parser.add_argument('-dg', '--dgemm',
                        help='dgemm',
                        action='store_true',
                        )

    parser.add_argument('-rp', '--resp',
                        help='resp',
                        action='store_true',
                        )

    parser.add_argument('-nonbo', '--nonbo',
                        help='nonbo',
                        action='store_false',
                        )

    parser.add_argument('-mem', '--memory',
                        help='memory',
                        default='3000',
                        )

    parser.add_argument('-lc', '--ligandcharge',
                        help='ligand charge',
                        nargs=2,
                        action='append',
                        # default='',
                        )

    parser.add_argument('-rs', '--rsolv',
                        help='rsolv',
                        nargs=2,
                        action='append',
                        # default='',
                        )

    parser.add_argument('-ma', '--manual',
                        help='manual table',
                        default=None,
                        )

    parser.add_argument('-ft', '--fragitype',
                        help='fragment file type',
                        default='ajf',
                        choices=['ajf', 'config'],
                        )

    parser.add_argument('-bsse', '--bsse',
                        help='bsse',
                        action='store_true',
                        )

    # get args
    args = parser.parse_args()
    if args.target:
        need = ajf2inp.TARGETS[args.target]['ajfv']
        if args.ajfversion is None:
            args.ajfversion = need
        elif args.ajfversion != need:
            parser.error('-ajfv %s does not fit --target %s (it needs -ajfv %s)'
                         % (args.ajfversion, args.target, need))
        if args.pointcharge and not ajf2inp.TARGETS[args.target]['pointcharge']:
            parser.error('--target %s has no point-charge approximation; '
                         'use one of: %s' % (args.target, ', '.join(
                             t for t, s in ajf2inp.TARGETS.items()
                             if s['pointcharge'])))
    elif args.ajfversion is None:
        args.ajfversion = 'rev23'
    if args.pointcharge:
        named = {r[0] for r in (args.rsolv or [])}
        args.rsolv = (args.rsolv or []) + [
            [res, '0.0'] for res, _ in args.pointcharge if res not in named]
        kinds = sorted({res for res, _ in args.pointcharge})
        if len(kinds) > 1 and args.target is None:
            # with --target the same warning comes from ajf2inp's notes
            print('generateajf: WARNING: -pc names %d residues (%s); listing '
                  'more than one residue in PointCharge is not yet verified. '
                  'Check the "## Point Charge Approximation" section of the log'
                  % (len(kinds), ','.join(kinds)), file=sys.stderr)
    return args


def main():
    args = get_args()

    print('coord(pdb) =', args.incoord)
    print('solv = ', args.solvation)
    print('pbcnv = ', args.thicnv)
    print('atmrad =', args.atmrad)
    print('ajfversion =', args.ajfversion)
    print('np =', args.npro)
    print('pieda =', args.nopieda)
    print('cmm =', args.cmm)
    print('cpf =', args.nocpf)
    print('cpfver =', args.cpfver)
    print('basis =', args.basisset)
    print('method =', args.method)
    print('dgemm', args.dgemm)
    print('resp', args.resp)
    print('nbo', args.nonbo)
    print('memory', args.memory)
    print('ligand charge', args.ligandcharge)
    print('rsolv', args.rsolv)
    print('pointcharge', args.pointcharge)
    print('target', args.target)
    print('manual', args.manual)
    print('bsse', args.bsse)
    print('mldat', args.mldat)
    print('disp', args.disp)
    print('es_resp', args.es_resp)

    aobj = ampt.setfmo()

    # gen ajf file
    aobj.ajf_method = args.method
    aobj.ajf_basis_set = args.basisset
    aobj.abinit_ver = args.ajfversion
    aobj.autofrag = True
    aobj.piedaflag = args.nopieda
    aobj.cpfflag = args.nocpf
    aobj.cpfver = args.cpfver
    aobj.cmmflag = args.cmm
    aobj.npro = args.npro
    aobj.pbmolrad = args.atmrad
    aobj.readgeom = args.incoord
    aobj.solv_flag = args.solvation
    aobj.pbcnv = args.thicnv
    aobj.dgemm = args.dgemm
    aobj.resp = args.resp
    aobj.nbo = args.nonbo
    aobj.memory = args.memory
    aobj.ligchg = args.ligandcharge
    aobj.rsolv = args.rsolv
    aobj.pointcharge = args.pointcharge
    aobj.bsseflag = args.bsse
    aobj.disp = args.disp
    aobj.es_resp = args.es_resp

    if args.mldat:
        aobj.mldatfrag = args.mldat
        aobj.mllimit = args.mllimit

    # aobj.writegeom = os.path.splitext(aobj.readgeom)[0] + '-' + aobj.ajf_method + '-' + aobj.ajf_basis_set.replace('*', 'd') + ".cpf'"

    if args.manual:
        aobj.autofrag = False
        print('manual mode')

        # read fragment file from ajf
        fragfile = args.manual
        # e.g. '-ma xxxxx.ajf -ft ajf' or '-ma segment_data.dat -ft config'

        # write segment config file
        if args.fragitype == 'ajf':
            aobj.getfragdict([fragfile], 'segment_data.dat')
            # fatomnums, fchgs, fbaas, fatminfos, connects = aobj.getfragtable(tgtmolsets, atomnumsets, nameidMol)

            # name setting
            head, ext = os.path.splitext(fragfile)
            ftemp = head.split('/')[-1]
            print(ftemp)

            aobj.getfragtable([ftemp])

        if args.fragitype == 'config':
            # name setting
            head, ext = os.path.splitext(fragfile)
            ftemp = head.split('/')[-1]
            print(ftemp)

            fdata = {}
            with open(fragfile, "r") as _f:
                _tree = ast.parse(_f.read())
            for _node in _tree.body:
                if isinstance(_node, ast.Assign) and len(_node.targets) == 1 and isinstance(_node.targets[0], ast.Name):
                    fdata[_node.targets[0].id] = ast.literal_eval(_node.value)
            ftemp = fdata['seg_data'][0]['name']

            aobj.getfragtable([ftemp])
            # print (frag_atoms, frag_charges)
        # aobj.saveajf()

    addstr = ''

    if aobj.solv_flag:
        addstr += '-pbcnv' + str(aobj.pbcnv) + '-' + aobj.pbmolrad

    if aobj.bsseflag:
        addstr += '-bsse'

    if not aobj.piedaflag:
        addstr += '-nopieda'

    if not aobj.cpfflag:
        addstr += '-nocpf'

    if aobj.nbo:
        addstr += '-nbo'

    if aobj.resp:
        addstr += '-resp'

    fname = os.path.splitext(aobj.readgeom)[0] + '-' + aobj.ajf_method + '-' + aobj.ajf_basis_set.replace('*', 'd') + addstr
    ajfname = fname + '.ajf'
    aobj.writegeom = "'" + fname + ".cpf'"
    if aobj.mllimit == 0:
        aobj.mldatname = "'" + fname + ".mldat'"
    else:
        aobj.mldatname = "'" + fname + "limit" + str(aobj.mllimit) + ".mldat'"
    aobj.saveajf(ajfname)

    if args.target:
        notes = []
        try:
            inpname = ajf2inp.write_inp(ajfname, args.target, notes=notes)
        except ajf2inp.Ajf2InpError as e:
            sys.exit('generateajf: cannot write the .inp for %s: %s'
                     % (args.target, e))
        print('inp (%s):' % args.target, inpname)
        for n in notes:
            if not n.startswith('&TYPEFRAG'):
                print('  note:', n)


    '''
    pb
    bsse
    nopieda
    nbo
    esp
    '''


if __name__ == "__main__":
    main()
