"""Write four artificial annotation sets for software training; no source organism."""
from pathlib import Path
from random import Random
from itertools import product

def generate(root):
    root.mkdir(parents=True,exist_ok=False)
    rng=Random(108)
    table=dict(zip(("".join(t) for t in product("TCAG",repeat=3)),
                   "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
    codons={a:[c for c,b in table.items() if a==b] for a in 'ACDEFGHIKLMNPQRSTVWY'}
    peps=['M'+''.join(rng.choices(list(codons),k=125)) for i in range(80)]
    manifest=['species\tgff\tpep\tcds']
    for tag in 'ABCD':
        gff=['##gff-version 3']
        fasta=[]
        cds=[]
        for i,pep in enumerate(peps):
            start=i%40*1000+1
            chrom=f'{tag}_chr{i//40+1}'
            if tag=='D' and i>=40:
                chrom=f'D_scaffold{1+(i-40)//20}'
                start=i%20*1000+1
            gene=f'{tag}{i+1:03d}'
            tx=gene+'.1'
            for kind,attr in [('gene','ID='+gene),('mRNA',f'ID={tx};Parent={gene}'),('CDS',f'ID=cds-{gene};Parent={tx}')]:
                phase='0' if kind=='CDS' else '.'
                gff.append(f'{chrom}\tdemo\t{kind}\t{start}\t{start+377}\t.\t+\t{phase}\t{attr}')
            dna=''.join(rng.choice(codons[a]) if rng.random()<.12 else codons[a][0] for a in pep)
            fasta.append('>'+tx+'\n'+pep)
            cds.append('>'+tx+'\n'+dna)
        for ext,lines in [('gff3',gff),('pep.fa',fasta),('cds.fa',cds)]:
            (root/f'{tag}.{ext}').write_text('\n'.join(lines)+'\n',encoding='ascii')
        manifest.append(f'{tag}\t{tag}.gff3\t{tag}.pep.fa\t{tag}.cds.fa')
    (root/'species.tsv').write_text('\n'.join(manifest)+'\n',encoding='ascii')

if __name__=='__main__':
    generate(Path(__file__).with_name('tutorial'))

