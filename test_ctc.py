"""Synthetic regression tests for CTC routing, translation and GFF3 model merging."""
from collections import Counter
import csv
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from urllib.parse import unquote
from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('ctc', ROOT/'ctc.py')
ctc = importlib.util.module_from_spec(spec);spec.loader.exec_module(ctc)


def feature(seq, kind, start, end, attrs, strand='+', phase='.'):
    return f'{seq}\tPredictor\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attrs}\n'


def model(seq, gene, transcript, start=1, status='', strand='+'):
    extra=';'+status if status else ''
    return (feature(seq,'gene',start,start+8,f'ID={gene};Name={gene}{extra}',strand)+
            feature(seq,'mRNA',start,start+8,f'ID={transcript};Parent={gene}',strand)+
            feature(seq,'CDS',start,start+8,f'ID={transcript}.part1;Parent={transcript}',strand,'0'))


def native(root, tool, gff, records):
    directory=root/tool;directory.mkdir()
    (directory/'prediction.gff3').write_text('##gff-version 3\n'+gff)
    for filename,col in [('cds.fa',1),('proteins.fa',2)]:
        (directory/filename).write_text(''.join(f'>{r[0]}\n{r[col]}\n' for r in records))
    return directory


def id_map(directory):
    with (directory/'id_map.tsv').open() as handle:
        rows=csv.DictReader(handle,delimiter='\t')
        assert rows.fieldnames==['new_id','original_id']
        return {r['new_id']:r['original_id'] for r in rows}


class CTCTests(unittest.TestCase):
    def test_boundaries_and_duplicate_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            for tool in ['tiberius','carbon_a','combined']:(root/tool).mkdir()
            f=root/'input.fa'
            f.write_text(''.join(f'>r{i} description\n'+('A'*n)+'\n' for i,n in enumerate([999,1000,10000,10001])))
            counts=ctc.split_fasta(f,root,1000,10000)
            self.assertEqual(counts,{'tiberius':{'records':2,'bp':11000},'carbon_a':{'records':1,'bp':10001},'skipped':{'records':1,'bp':999}})
            f.write_text('>dup one\nA\n>dup two\nA\n')
            with self.assertRaisesRegex(ValueError,'Duplicate'):ctc.split_fasta(f,root,1,10)

    def test_genetic_codes_stops_and_partial_codons(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'cds.fa'
            source.write_text('>g1|t1|chr:0-9(+)\nATGCTGTAA\n>t2\nATGTAANNN\n>t3\nATGA\n>t4\nATGAA\n>t5\nGCNTAA\n>t6\nATGTAATAA\n')
            for code,expected in [('1','ML'),('12','MS'),('26','MA')]:
                summary=ctc.translate_cds(source,root/'proteins.fa',root/'check.tsv',int(code))
                proteins=dict(ctc.fasta(root/'proteins.fa'))
                self.assertEqual(proteins['g1|t1|chr:0-9(+)'],expected)
                self.assertEqual(proteins['t2'],'M*X')
                self.assertEqual(proteins['t3'],'M')
                self.assertEqual(proteins['t4'],'M')
                self.assertEqual(proteins['t5'],'A')
                self.assertEqual(proteins['t6'],'M*')
                self.assertEqual(summary['internal_stops'],2)
                self.assertEqual(summary['partial_codons'],2)
            source.write_text('>ambiguous\nRAY\n')
            ctc.translate_cds(source,root/'proteins.fa',root/'check.tsv')
            self.assertEqual(dict(ctc.fasta(root/'proteins.fa'))['ambiguous'],'B')

    def test_ncbi_codes_and_native_limits(self):
        supported=[1,3,4,5,6,9,10,11,12,13,14,15,16,21,24,25,26,29,30,32,33]
        for code in supported:
            table=ctc.codon_table(code)
            self.assertEqual(len(table),64)
            self.assertTrue({c for c,a in table.items() if a=='*'} <= {'TAA','TAG','TGA'})
        for code,codon,expected in [(3,'CTG','T'),(4,'TGA','W'),(6,'TAA','Q'),
                (10,'TGA','C'),(25,'TGA','G'),(29,'TAA','Y'),(30,'TAG','E'),(32,'TAG','W')]:
            self.assertEqual(ctc.codon_table(code)[codon],expected)
        for code in [2,22,23,27,28,31]:
            with self.assertRaisesRegex(ValueError,'Carbon-A'):ctc.codon_table(code)
        for code in [0,7,8,17,34,-1]:
            with self.assertRaisesRegex(ValueError,'Unknown or discontinued'):ctc.codon_table(code)

    def test_complete_selection_native_ids_and_incomplete_exclusion(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);out=root/'combined';out.mkdir()
            t=native(root,'tiberius',model('b','old1','tx1')+model('a','old2','tx2',30),
                [('old1|tx1|b:0-9(+) description','ATGTAATAA','M*'),('old2|tx2|a:29-38(+)','ATGNNNTAA','MX')])
            c=native(root,'carbon_a',model('a','gene1','mrna1',1,'status=complete;confidence=1')+
                model('a','gene2','mrna2',12,'status=incomplete;confidence=1')+
                model('a','gene3','mrna3',50,'status=complete;confidence=0.001'),
                [('gene1 status=complete','ATGCTGTAA','MS'),('gene2 status=incomplete','ATGCTG','MS'),('gene3','ATGCTGTAA','MS')])
            before={p:p.read_bytes() for d in [t,c] for p in d.iterdir()}
            stats=ctc.combine_models([('tiberius',t),('carbon_a',c)],out)
            self.assertEqual(stats['models'],3);self.assertEqual(stats['carbon_a_confidence_excluded'],1);self.assertEqual(stats['carbon_a_incomplete_excluded'],1)
            self.assertEqual(id_map(out),{'g1.t1':'carbon_a:gene1','g2.t1':'tiberius:old2|tx2|a:29-38(+)','g3.t1':'tiberius:old1|tx1|b:0-9(+)'})
            expected=['g1.t1','g2.t1','g3.t1']
            self.assertEqual(list(ctc.fasta_index(out/'cds.fa')),expected)
            self.assertEqual(list(ctc.fasta_index(out/'proteins.fa')),expected)
            self.assertIn('>g3.t1\n',(out/'proteins.fa').read_text())
            self.assertIn('M*',(out/'proteins.fa').read_text())
            self.assertNotIn('confidence=',(out/'prediction.gff3').read_text())
            self.assertNotIn('Name=',(out/'prediction.gff3').read_text())
            self.assertNotIn('status=incomplete',(out/'prediction.gff3').read_text())
            self.assertTrue(all(p.read_bytes()==data for p,data in before.items()))
            stats=ctc.combine_models([('tiberius',t),('carbon_a',c)],out,confidence_threshold=0)
            self.assertEqual(stats['models'],4);self.assertEqual(stats['carbon_a_incomplete_excluded'],1)
            self.assertNotIn('carbon_a:gene2',id_map(out).values())
            self.assertTrue(all(p.read_bytes()==data for p,data in before.items()))

    def test_confidence_thresholds_na_and_invalid_scores(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);out=root/'combined';out.mkdir()
            scores=['0.0999','0.1','0.1001','NA','NA']
            gff=''.join(model('x',f'g{i}',f't{i}',1+12*i,
                f"status={'incomplete' if i>=3 else 'complete'};confidence={score}")
                for i,score in enumerate(scores))
            c=native(root,'carbon_a',gff,[(f'g{i}','ATGCTGTAA','ML') for i in range(5)])
            before={p:p.read_bytes() for p in c.iterdir()}
            for threshold,expected in [(.1,{'g1','g2'}),(0,{'g0','g1','g2'}),(1,set())]:
                stats=ctc.combine_models([('carbon_a',c)],out,confidence_threshold=threshold)
                mapping=id_map(out)
                self.assertEqual(set(mapping.values()),{'carbon_a:'+x for x in expected})
                self.assertEqual(set(ctc.fasta_index(out/'cds.fa')),set(mapping))
                self.assertEqual(set(ctc.fasta_index(out/'proteins.fa')),set(mapping))
                rows,_=ctc.read_gff(out/'prediction.gff3')
                self.assertEqual(len({r['attrs']['ID'] for r in rows if r['fields'][2]=='gene'}),len(expected))
                self.assertEqual(stats['models']+stats['carbon_a_incomplete_excluded']+
                    stats['carbon_a_confidence_excluded'],5)
            self.assertTrue(all(p.read_bytes()==data for p,data in before.items()))
            for bad in [-.1,1.1,float('nan'),float('inf')]:
                with self.assertRaisesRegex(ValueError,'confidence-threshold'):
                    ctc.combine_models([('carbon_a',c)],out,confidence_threshold=bad)
            for bad in ['NA','nan','inf','-0.1','1.1','bad',None]:
                attrs='status=complete'+('' if bad is None else ';confidence='+bad)
                (c/'prediction.gff3').write_text(model('x','g0','t0',1,attrs))
                for filename,sequence in [('cds.fa','ATGCTGTAA'),('proteins.fa','ML')]:
                    (c/filename).write_text('>g0\n'+sequence+'\n')
                with self.assertRaises(ValueError):ctc.combine_models([('carbon_a',c)],out)

    def test_native_discontinuous_features_and_shared_references(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);out=root/'combined';out.mkdir()
            gff=feature('x','gene',1,30,'ID=gene;Name=Biological_name','-')
            for transcript in ['a','b']:
                gff+=feature('x','mRNA',1,30,f'ID={transcript};Parent=gene','-')
            for start,end,phase in [(1,3,'2'),(20,25,'0')]:
                gff+=feature('x','CDS',start,end,'ID=shared;Parent=a,b;confidence=NA','-',phase)
            gff+=feature('x','exon',20,25,'ID=exon;Parent=a,b;Derives_from=shared','-')
            t=native(root,'tiberius',gff,[('gene|a|x:0-30(-)','ATGCTGTAA','ML'),('gene|b|x:0-30(-)','ATGCTGTAA','ML')])
            ctc.combine_models([('tiberius',t)],out)
            rows,features=ctc.read_gff(out/'prediction.gff3')
            self.assertEqual(len(features['shared_cds1']),2)
            self.assertEqual(features['shared_cds1'][0]['attrs']['Parent'],'g1.t1,g1.t2')
            self.assertFalse(any(r['fields'][2]=='exon' for r in rows))
            self.assertTrue(all(set(r['attrs']) <= {'ID','Parent'} for r in rows))
            self.assertEqual(id_map(out),{'g1.t1':'tiberius:gene|a|x:0-30(-)','g1.t2':'tiberius:gene|b|x:0-30(-)'})
            self.assertEqual([r['fields'][7] for r in features['shared_cds1']],['2','0'])

    def test_unified_translation_preserves_native_outputs_and_excludes_partial(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);out=root/'combined';out.mkdir()
            t=native(root,'tiberius',model('x','gT','tT'),[('gT|tT|x:0-9(+)','ATGCTGTAA','ML')])
            gff=model('y','gC','tC',1,'status=complete;confidence=1')
            for tag,strand in [('p','+'),('m','-')]:
                gff+=feature(tag,'gene',1,25,f'ID=g{tag};status=incomplete;confidence=NA',strand)
                gff+=feature(tag,'mRNA',1,25,f'ID=t{tag};Parent=g{tag}',strand)
                # The first CDS in transcript direction has phase 2, regardless of row order.
                for start,end,phase in ([(1,5,'2'),(20,25,'0')] if strand=='+' else [(1,6,'0'),(21,25,'2')]):
                    gff+=feature(tag,'CDS',start,end,f'ID=t{tag}.cds;Parent=t{tag}',strand,phase)
            c=native(root,'carbon_a',gff,[('gC description','ATGGCNTAA','MX'),
                ('gp partial','CCATGCTGTAA','MS'),('gm partial','CCATGCTGTAA','MS')])
            before={p:p.read_bytes() for d in [t,c] for p in d.iterdir()}
            stats=ctc.combine_models([('tiberius',t),('carbon_a',c)],out,code=12)
            proteins=ctc.fasta_index(out/'proteins.fa')
            self.assertEqual({k:v[1] for k,v in proteins.items()},
                {'g1.t1':'MS','g2.t1':'MA'})
            with (out/'translation.tsv').open() as handle:
                checks={r['sequence']:r for r in csv.DictReader(handle,delimiter='\t')}
            self.assertEqual(set(checks),{'g1.t1','g2.t1'})
            self.assertEqual(stats['translation']['records'],2)
            self.assertEqual(stats['carbon_a_incomplete_excluded'],2)
            self.assertTrue(all(p.read_bytes()==data for p,data in before.items()))
            self.assertEqual([seq for _,seq in ctc.fasta(out/'cds.fa')],['ATGCTGTAA','ATGGCNTAA'])

    def test_translation_initial_phase_and_trailing_residues(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'cds.fa'
            source.write_text('>one\nAATGCTGTAAA\n>two\nCCATGCTGTAA\n')
            stats=ctc.translate_cds(source,root/'proteins.fa',root/'check.tsv',12,{'one':1,'two':2})
            self.assertEqual(dict(ctc.fasta(root/'proteins.fa')),{'one':'MS','two':'MS'})
            self.assertEqual(stats['partial_codons'],1)
            with self.assertRaisesRegex(ValueError,'initial CDS phase'):
                ctc.translate_cds(source,root/'proteins.fa',root/'check.tsv',12,{'one':3,'two':2})
            with self.assertRaisesRegex(ValueError,'unmatched'):
                ctc.translate_cds(source,root/'proteins.fa',root/'check.tsv',12,{'one':1})

    def test_native_collisions_are_separated_in_combined_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);out=root/'combined';out.mkdir()
            t=native(root,'tiberius',model('x','g','tx'),[('g|tx|x:0-9(+)','ATGCTGTAA','ML')])
            c=native(root,'carbon_a',model('y','g','mrna',1,'status=complete;confidence=1'),[('g','ATGCTGTAA','ML')])
            ctc.combine_models([('tiberius',t),('carbon_a',c)],out)
            self.assertEqual(id_map(out),{'g1.t1':'tiberius:g|tx|x:0-9(+)','g2.t1':'carbon_a:g'})
            _,features=ctc.read_gff(out/'prediction.gff3')
            self.assertEqual(set(features),{'g1','g1.t1','g1.t1.cds','g2','g2.t1','g2.t1.cds'})

    def test_record_order_discontinuous_cds_and_exon_removal(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);out=root/'combined';out.mkdir()
            gff=model('a','late','late_tx')
            gff+=feature('z','gene',1,30,'ID=early;Name=early','-')
            gff+=feature('z','mRNA',1,30,'ID=early_tx;Parent=early','-')
            for index,start,end,phase in [(1,1,3,'2'),(2,20,25,'0')]:
                gff+=feature('z','CDS',start,end,f'ID=old_cds{index};Parent=early_tx','-',phase)
                gff+=feature('z','exon',start,end,f'Parent=early_tx','-')
            t=native(root,'tiberius',gff,[('late|late_tx|a:0-9(+)','ATGCTGTAA','ML'),
                ('early|early_tx|z:0-30(-)','ATGCTGTAA','ML')])
            ctc.combine_models([('tiberius',t)],out,record_order={'z':0,'a':1})
            _,features=ctc.read_gff(out/'prediction.gff3')
            self.assertEqual(features['g1'][0]['fields'][0],'z')
            self.assertEqual(features['g1'][0]['attrs'],{'ID':'g1'})
            self.assertEqual(len(features['g1.t1.cds']),2)
            self.assertFalse(any('exon' in key for key in features))
            self.assertEqual(id_map(out)['g1.t1'],'tiberius:early|early_tx|z:0-30(-)')
            before={p.name:p.read_bytes() for p in out.iterdir()}
            ctc.combine_models([('tiberius',t)],out,record_order={'z':0,'a':1})
            self.assertEqual(before,{p.name:p.read_bytes() for p in out.iterdir()})

    def test_invalid_references_and_duplicate_features_fail(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'test.gff3'
            path.write_text(feature('x','CDS',1,9,'ID=c;Parent=absent','+','0'))
            with self.assertRaisesRegex(ValueError,'Dangling'):ctc.read_gff(path)
            path.write_text(feature('x','gene',1,9,'ID=g')+feature('x','mRNA',1,9,'ID=g'))
            with self.assertRaisesRegex(ValueError,'Duplicate'):ctc.read_gff(path)

    def test_pipeline_empty_subsets_numeric_code_and_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);binpath=root/'env/bin';binpath.mkdir(parents=True)
            mock=binpath/'python'
            mock.write_text('#!'+sys.executable+'\n'+'''import json,pathlib,sys
args=sys.argv
if '--fail' in args:sys.exit(7)
tiberius='--genome' in args
f=pathlib.Path(args[args.index('--genome' if tiberius else '--input')+1])
p=pathlib.Path(args[args.index('--out')+1]) if tiberius else pathlib.Path(args[args.index('--output-dir')+1])/'prediction.gff'
p.parent.mkdir(parents=True,exist_ok=True)
gene,tx=('gT','tT') if tiberius else ('gC','tC')
seq=next(l[1:].split()[0] for l in f.read_text().splitlines() if l.startswith('>'))
p.write_text('##gff-version 3\\n'+seq+'\\tmock\\tgene\\t1\\t9\\t.\\t+\\t.\\tID='+gene+';status=complete;confidence=0.1\\n'+seq+'\\tmock\\tmRNA\\t1\\t9\\t.\\t+\\t.\\tID='+tx+';Parent='+gene+'\\n'+seq+'\\tmock\\tCDS\\t1\\t9\\t.\\t+\\t0\\tID='+tx+'.cds;Parent='+tx+'\\n')
if tiberius:
 pathlib.Path(args[args.index('--codingseq')+1]).write_text('>gT|tT|chr:0-9(+) description\\nATGCTGTAA\\n')
 pathlib.Path(args[args.index('--protseq')+1]).write_text('>gT|tT|chr:0-9(+) description\\nML\\n')
else:
 table=json.loads(pathlib.Path(args[args.index('--codon-table')+1]).read_text())
 assert args[args.index('--min-record-length')+1]=='0'
 (p.parent/'prediction.fna').write_text('>gC status=complete\\nATGCTGTAA\\n')
 (p.parent/'prediction.faa').write_text('>gC status=complete\\nM'+table['CTG']+'\\n')
''');mock.chmod(0o755)
            pipeline=root/'carbon/annotation_pipeline';pipeline.mkdir(parents=True)
            (pipeline/'run_annotation.sh').write_text('#!/bin/sh\npython "$@"\n')
            for label,lengths in [('mixed',[1000,10001]),('short',[1000]),('long',[10001]),('skipped',[999]),('failure',[1000])]:
                f=root/(label+'.fa');f.write_text(''.join(f'>r{i}\n'+('A'*n)+'\n' for i,n in enumerate(lengths)))
                out=root/label
                command=[sys.executable,str(ROOT/'ctc.py'),'--input',str(f),'--output',str(out),'--cutoff-length','10000',
                    '--tiberius-path',str(mock),'--tiberius-model',str(root/'model'),'--carbon-a-path',str(mock),'--carbon-a-model',str(root/'carbon'), '--codon-table','12']
                if label=='failure':command+=['--tiberius-args=--fail']
                result=subprocess.run(command,capture_output=True,text=True)
                report=json.loads((out/'combined/run.json').read_text())
                self.assertEqual(report['confidence_threshold'],0.1)
                if label=='failure':
                    self.assertNotEqual(result.returncode,0);self.assertEqual(report['status'],'failed')
                else:
                    self.assertEqual(result.returncode,0,result.stderr)
                    self.assertEqual({p.name for p in out.iterdir()},{'tiberius','carbon_a','combined'})
                    self.assertEqual(report['combined']['models'],sum(n>=1000 for n in lengths))
                    if report['routing']['tiberius']['records']:
                        self.assertEqual((out/'tiberius/proteins.fa').read_text(),'>gT|tT|chr:0-9(+) description\nML\n')
                        self.assertEqual(ctc.fasta_index(out/'combined/proteins.fa')['g1.t1'][1],'MS')
                    self.assertTrue((out/'combined/translation.tsv').exists())
                    self.assertFalse((out/'combined/gff3_map.tsv').exists())
                    self.assertFalse((out/'tiberius/translation.tsv').exists())
                    self.assertNotEqual(subprocess.run(command,capture_output=True).returncode,0)
                    rejected=subprocess.run(command+['--include-incomplete'],capture_output=True,text=True)
                    self.assertIn('unrecognized arguments: --include-incomplete',rejected.stderr)


# Independent checks against the selected native models.
def read_gff(path):
    rows=[]
    for line in path.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        fields=line.split('\t')
        assert len(fields)==9, path
        attrs=dict(item.split('=',1) for item in fields[8].split(';') if '=' in item)
        rows.append((fields,attrs))
    return rows


def parents(attrs):
    return [unquote(p) for p in attrs.get('Parent','').split(',') if p]


def signature(fields):
    return tuple('mRNA' if i==2 and value=='transcript' else value for i,value in enumerate(fields[:8]))


def sequences(path):
    result={}
    with path.open() as handle:
        for record in SeqIO.parse(handle,'fasta'):
            assert record.id not in result, f'Duplicate FASTA ID: {record.id}'
            result[record.id]=str(record.seq)
    return result


def verify_equivalence(sources, combined, code=1, threshold=0.1):
    expected={}
    expected_cds_rows=Counter()
    for tool,directory in sources:
        rows=read_gff(directory/'prediction.gff3')
        genes={unquote(a['ID']):(f,a) for f,a in rows if f[2]=='gene'}
        transcripts={unquote(a['ID']):(f,a) for f,a in rows if f[2] in {'mRNA','transcript'}}
        by_gene={}
        for transcript,(_,attrs) in transcripts.items():
            for gene in parents(attrs):
                by_gene.setdefault(gene,[]).append(transcript)
        allowed=set(genes)
        if tool=='carbon_a':
            allowed={g for g,(_,a) in genes.items() if a['status']=='complete' and float(a['confidence'])>=threshold}
        cds_rows={t:[] for t in transcripts}
        for fields,attrs in rows:
            if fields[2]=='CDS':
                for transcript in parents(attrs):
                    cds_rows[transcript].append(fields)
                if all(set(parents(transcripts[t][1])) <= allowed for t in parents(attrs)):
                    expected_cds_rows[(signature(fields),tuple(sorted((tool,t) for t in parents(attrs))))]+=1
        native_proteins=sequences(directory/'proteins.fa')
        for original,dna in sequences(directory/'cds.fa').items():
            assert original in native_proteins
            if tool=='tiberius':
                transcript=original if original in transcripts else original.split('|')[1]
            else:
                candidates=by_gene.get(original,[])
                transcript=original if original in transcripts else candidates[0]
                assert original in transcripts or len(candidates)==1
            fields,attrs=transcripts[transcript]
            ancestor=set(parents(attrs))
            assert ancestor <= set(genes)
            if not ancestor <= allowed:
                continue
            segments=cds_rows[transcript]
            first=sorted(segments,key=lambda f:int(f[3]),reverse=fields[6]=='-')[0]
            phase=int(first[7])
            oriented=dna.upper().replace('U','T')[phase:]
            usable=oriented[:3*(len(oriented)//3)]
            protein=str(Seq(usable).translate(table=code,cds=False,to_stop=False))
            if protein.endswith('*'):
                protein=protein[:-1]
            expected[tool+':'+original]=dict(tool=tool,transcript=transcript,fields=signature(fields),
                genes={g:signature(genes[g][0]) for g in ancestor},segments=Counter(signature(f) for f in segments),
                dna=dna,protein=protein)
    with (combined/'id_map.tsv').open() as handle:
        reader=csv.DictReader(handle,delimiter='\t')
        assert reader.fieldnames==['new_id','original_id']
        mapping=list(reader)
    new_to_old={r['new_id']:r['original_id'] for r in mapping}
    assert len(new_to_old)==len(mapping)==len(expected)
    assert set(new_to_old.values())==set(expected)
    dna=sequences(combined/'cds.fa');protein=sequences(combined/'proteins.fa')
    assert set(dna)==set(protein)==set(new_to_old)
    for name in ['cds.fa','proteins.fa']:
        with (combined/name).open() as handle:
            assert all(r.description==r.id for r in SeqIO.parse(handle,'fasta'))
    rows=read_gff(combined/'prediction.gff3')
    assert all(f[2] in {'gene','mRNA','CDS'} and set(a)<= {'ID','Parent'} for f,a in rows)
    features={}
    for fields,attrs in rows:
        features.setdefault(attrs['ID'],[]).append((fields,attrs))
    for key,parts in features.items():
        assert len({(f[0],f[2],f[6],a.get('Parent')) for f,a in parts})==1
        assert len({(f[3],f[4]) for f,a in parts})==len(parts)
        if parts[0][0][2]!='CDS':
            assert len(parts)==1
        assert all(p in features for _,a in parts for p in parents(a))
    assert set(new_to_old)=={a['ID'] for f,a in rows if f[2]=='mRNA'}
    segments={t:[] for t in new_to_old};observed_cds_rows=Counter()
    for fields,attrs in rows:
        if fields[2]=='CDS':
            for t in parents(attrs):
                segments[t].append(signature(fields))
            original_parents=tuple(sorted((expected[new_to_old[t]]['tool'],expected[new_to_old[t]]['transcript']) for t in parents(attrs)))
            observed_cds_rows[(signature(fields),original_parents)]+=1
    assert expected_cds_rows==observed_cds_rows, 'CDS rows or their Parent associations changed'
    gene_mapping={}
    for new,old in new_to_old.items():
        e=expected[old];fields,attrs=features[new][0]
        assert signature(fields)==e['fields'], new
        assert Counter(segments[new])==e['segments'], new
        assert dna[new]==e['dna'] and protein[new]==e['protein'], new
        native_genes=e['genes']
        combined_genes={g:signature(features[g][0][0]) for g in parents(attrs)}
        assert Counter(native_genes.values())==Counter(combined_genes.values()), new
        # Normal native models have one gene; retain isoform-to-gene associations.
        if len(native_genes)==1:
            origin=(e['tool'],next(iter(native_genes)))
            renamed=next(iter(combined_genes))
            assert gene_mapping.setdefault(origin,renamed)==renamed
    assert len(set(gene_mapping.values()))==len(gene_mapping)
    assert {a['ID'] for f,a in rows if f[2]=='gene'}=={p for f,a in rows if f[2]=='mRNA' for p in parents(a)}
    return dict(models=len(mapping),genes=sum(f[2]=='gene' for f,a in rows),cds_rows=sum(f[2]=='CDS' for f,a in rows),passed=True)


class EquivalenceTests(unittest.TestCase):
    def fixture(self,root):
        out=root/'combined';out.mkdir()
        t=native(root,'tiberius',model('x','gT','tT'),[('gT|tT|x:0-9(+)','ATGCTGTAA','ML')])
        c=native(root,'carbon_a',model('y','gC','tC',1,'status=complete;confidence=0.1')+
            model('y','gP','tP',20,'status=incomplete;confidence=NA'),
            [('gC','ATGGCTTAA','MA'),('gP','ATGCTG','MS')])
        sources=[('tiberius',t),('carbon_a',c)]
        ctc.combine_models(sources,out,code=12)
        return sources,out

    def test_matches_selected_union(self):
        with tempfile.TemporaryDirectory() as tmp:
            sources,out=self.fixture(Path(tmp))
            result=verify_equivalence(sources,out,12)
            self.assertEqual(result,dict(models=2,genes=2,cds_rows=2,passed=True))
            rows,_=ctc.read_gff(out/'prediction.gff3')
            self.assertTrue(all(set(r['attrs']) <= {'ID','Parent'} for r in rows))

    def test_detects_sequence_or_mapping_corruption(self):
        with tempfile.TemporaryDirectory() as tmp:
            sources,out=self.fixture(Path(tmp))
            for name,old,new in [('cds.fa','ATGGCTTAA','ATGGCCTAA'),('proteins.fa','MA','MF'),
                    ('id_map.tsv','carbon_a:gC','carbon_a:gP')]:
                path=out/name;content=path.read_text();path.write_text(content.replace(old,new))
                with self.assertRaises(AssertionError):verify_equivalence(sources,out,12)
                path.write_text(content)

    def test_detects_coordinate_or_parent_corruption(self):
        with tempfile.TemporaryDirectory() as tmp:
            sources,out=self.fixture(Path(tmp));path=out/'prediction.gff3';content=path.read_text()
            for old,new in [('CDS\t1\t9','CDS\t2\t9'),('ID=g2.t1;Parent=g2','ID=g2.t1;Parent=g1')]:
                path.write_text(content.replace(old,new))
                with self.assertRaises(AssertionError):verify_equivalence(sources,out,12)
                path.write_text(content)


if __name__ == '__main__':
    unittest.main()
