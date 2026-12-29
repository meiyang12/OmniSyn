"""Generate a synthetic pair and test the installed release, entirely offline."""
from pathlib import Path
import json, sys
from omnisyn.cli import main

def example(folder):
    folder.mkdir(parents=True,exist_ok=False)
    for s in 'AB':
        lines=['##gff-version 3']
        pep=[]
        for i in range(60):
            p=s+str(i)
            for feature,attr in [('gene','ID='+p),('mRNA','ID='+p+'.1;Parent='+p)]:
                lines.append(f'{s}_chr1\tsim\t{feature}\t{i*1000+1}\t{i*1000+601}\t.\t+\t.\t{attr}')
            pep.append('>'+p+'.1\nM'+'A'*30)
        (folder/(s+'.gff3')).write_text('\n'.join(lines)+'\n')
        (folder/(s+'.pep.fa')).write_text('\n'.join(pep)+'\n')
    (folder/'pair.m8').write_text(''.join(f'A{i+5}\tB{i+10}\t95\t31\t1\t0\t1\t31\t1\t31\t1e-40\t220\n' for i in range(20)))

if __name__=='__main__':
    root=Path(sys.argv[1]).resolve()
    example(root)
    args=['run','--mode','seq','--threads','2','--permutations','200','--hits',str(root/'pair.m8'),'--outdir',str(root/'results')]
    for s in 'AB':
        args.extend(['--gff-'+s.lower(),str(root/(s+'.gff3')),'--pep-'+s.lower(),str(root/(s+'.pep.fa'))])
    if main(args):raise SystemExit('pipeline failed')
    summary=json.loads((root/'results/03_chain/chain_summary.json').read_text())
    if (summary['n_retained_blocks'],summary['n_retained_anchors'],summary['calibration'])!=(1,20,'joint_conditional_v2'):
        raise SystemExit(summary)
    print('PASS: 1 block, 20 anchors, joint_conditional_v2')
