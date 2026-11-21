"""Generic resolution and strucVis-compatible coverage audit, independent of sample names."""
import hashlib,re
from pathlib import Path
class CoverageError(ValueError):pass
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def ident(s):
 if not re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.-]*',s):raise CoverageError('unsafe identifier '+s)
 return s
def resolve_coverage(folder,candidate):
 candidate=ident(candidate);folder=Path(folder)
 pdfs=[folder/(candidate+x) for x in ('.pdf','.ps.pdf') if (folder/(candidate+x)).is_file()]
 if pdfs:
  if any(p.read_bytes()[:5]!=b'%PDF-' for p in pdfs):raise CoverageError('invalid PDF header')
  if len({sha(p) for p in pdfs})!=1:raise CoverageError('conflicting coverage PDFs: '+candidate)
  return pdfs[0]
 p=folder/(candidate+'.ps')
 return p if p.is_file() else None

def rna_interval(start,end,left,right,strand):
 start,end,left,right=map(int,(start,end,left,right))
 if strand not in ('+','-') or not start<=left<=right<=end:raise CoverageError('invalid genome interval/strand')
 return (left-start+1,right-start+1) if strand=='+' else (end-right+1,end-left+1)

def contribution(a,length,strand='plus'):
 excluded=4+256+512+1024+2048+(16 if strand=='plus' else 0)
 if a.flag & excluded or (strand=='minus' and not a.is_reverse):return None
 seq=a.query_sequence or ''
 if re.fullmatch('[ATGC]{5,}',seq) is None:return None
 if not a.cigartuples or any(op in (1,2,3,4,5,6) for op,n in a.cigartuples):return None
 start=a.reference_start
 if start<0 or start+len(seq)>length:return None
 weight=1
 if re.search(r'_Cd[0-9]+_[0-9]+$',a.query_name or '') and a.has_tag('XW'):
  v=a.get_tag('XW')
  if isinstance(v,int) and v>=0:weight=v
 stop=start+sum(n for op,n in a.cigartuples if op in (0,7,8))
 return start,min(stop,length),weight
