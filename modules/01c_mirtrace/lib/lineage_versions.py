import json,subprocess,sys,zipfile
from pathlib import Path
c=json.loads(Path(sys.argv[1]).read_text());tools=c['tools'];out={}
for tool,args in [('python',['--version']),('java',['-version']),('bowtie',['--version']),('bowtie_build',['--version']),('samtools',['--version'])]:
 q=subprocess.run([tools[tool]]+args,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,universal_newlines=True);assert q.returncode==0;out[tool]=q.stdout
with zipfile.ZipFile(tools['mirtrace_jar']) as z:out['mirtrace_maven']=z.read('META-INF/maven/se.scilifelab.mirtrace/miRTrace/pom.properties').decode()
q=subprocess.run([tools['javap'],'-classpath',tools['mirtrace_jar'],'-constants','se.scilifelab.mirtrace.Config'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,universal_newlines=True);assert q.returncode==0;out['actual_installed_mirtrace_constants']=q.stdout
Path(sys.argv[2]).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
