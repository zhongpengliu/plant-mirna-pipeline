import importlib.util,json,os,re,subprocess,sys,tempfile,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from coverage_assets import *
import pysam
class Basic(unittest.TestCase):
 def test_standard_pdf(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'abc.pdf';p.write_bytes(b'%PDF-1.4 abc');self.assertEqual(resolve_coverage(d,'abc'),p)
 def test_appended_pdf(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'abc.ps.pdf';p.write_bytes(b'%PDF-1.4 abc');self.assertEqual(resolve_coverage(d,'abc'),p)
 def test_missing(self):
  with tempfile.TemporaryDirectory() as d:self.assertIsNone(resolve_coverage(d,'abc'))
 def test_postscript(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'abc.ps';p.write_bytes(b'%!PS');self.assertEqual(resolve_coverage(d,'abc'),p)
 def test_bad_header(self):
  with tempfile.TemporaryDirectory() as d:
   (Path(d)/'abc.ps.pdf').write_bytes(b'not PDF')
   with self.assertRaises(CoverageError):resolve_coverage(d,'abc')
 def test_conflict(self):
  with tempfile.TemporaryDirectory() as d:
   (Path(d)/'abc.pdf').write_bytes(b'%PDF- one');(Path(d)/'abc.ps.pdf').write_bytes(b'%PDF- two')
   with self.assertRaises(CoverageError):resolve_coverage(d,'abc')
 def test_identical_alias(self):
  with tempfile.TemporaryDirectory() as d:
   (Path(d)/'abc.pdf').write_bytes(b'%PDF- same');(Path(d)/'abc.ps.pdf').write_bytes(b'%PDF- same');self.assertEqual(resolve_coverage(d,'abc').name,'abc.pdf')
 def test_path_escape(self):
  with self.assertRaises(CoverageError):ident('../abc')
 def test_plus_coords(self):self.assertEqual(rna_interval(100,199,109,129,'+'),(10,30))
 def test_minus_coords(self):self.assertEqual(rna_interval(100,199,169,189,'-'),(11,31))
 def test_coord_outside(self):
  with self.assertRaises(CoverageError):rna_interval(100,199,99,120,'+')
 def test_reverse_sequence(self):
  seq='ACGTTGCA';rc=seq.translate(str.maketrans('ACGT','TGCA'))[::-1];a,b=rna_interval(100,107,101,103,'-');self.assertEqual(rc[a-1:b],'ACG')
class ActualTool(unittest.TestCase):
 def test_sam_filters_weights_depth_real_strucvis(self):
  # Execute the installed official subroutine unchanged, not hard-coded score fixtures.
  c=json.loads((Path(__file__).resolve().parents[1]/'config/coverage_inputs.json').read_text());st=c['tools']['samtools'];source=Path(c['tools']['strucVis']).read_text();fn=source[source.index('sub g_depths {'):source.index('sub get_rna {')]
  hdr=pysam.AlignmentHeader.from_dict({'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'ref','LN':100}]})
  def record(q='read',flag=0,pos=10,cigar='10M',seq='A'*10,tag=''):
   return pysam.AlignedSegment.fromstring(f'{q}\t{flag}\tref\t{pos}\t255\t{cigar}\t*\t0\t0\t{seq}\t'+('I'*len(seq))+(('\t'+tag) if tag else ''),hdr)
  records=[record(),record(q='reverse',flag=16),record(q='weighted_Cd1_2',pos=20,tag='XW:i:3'),record(q='notcondensed',pos=30,tag='XW:i:8'),record(q='ambiguous',pos=35,seq='N'*10),record(q='short',pos=35,cigar='4M',seq='A'*4),record(q='clip',pos=40,cigar='2S8M'),record(q='indel',pos=40,cigar='4M1I5M')]+[record(q='flag'+str(f),flag=f,pos=45) for f in (256,512,1024,2048)]+[record(q='zero_Cd2_1',pos=60,tag='XW:i:0')]
  with tempfile.TemporaryDirectory() as d:
   d=Path(d);p=d/'a.bam'
   with pysam.AlignmentFile(str(p),'wb',header=hdr) as f:
    for a in sorted(records,key=lambda x:x.reference_start):f.write(a)
   subprocess.run([st,'index',str(p)],check=True)
   perl=fn+'\nmy %d=g_depths($ARGV[0],"ref:1-100",$ARGV[1]); print join(",", map {$d{$_}} 1..100);'
   env=dict(os.environ);env['PATH']=str(Path(st).parent)+':'+env.get('PATH','')
   for strand in ('plus','minus'):
    expected=[0]*100
    for a in records:
     hit=contribution(a,100,strand)
     if hit:
      s,e,w=hit
      for i in range(s,e):expected[i]+=w
    out=subprocess.run(['perl','-e',perl,str(p),strand],check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True,env=env)
    actual=list(map(int,out.stdout.split(',')));self.assertEqual(actual,expected)
    if strand=='plus':self.assertEqual(sum(actual),50);self.assertEqual(max(actual),3)
    else:self.assertEqual(sum(actual),10)
 def test_outside_and_wrong_strand(self):
  hdr=pysam.AlignmentHeader.from_dict({'SQ':[{'SN':'ref','LN':100}]});a=pysam.AlignedSegment.fromstring('x\t0\tref\t98\t255\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII',hdr);self.assertIsNone(contribution(a,100));a.reference_start=1;self.assertIsNone(contribution(a,100,'minus'))
if __name__=='__main__':unittest.main()
