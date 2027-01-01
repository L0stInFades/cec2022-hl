"""Instrument dev benchmarks for offline failure analysis. Not linked in scored runs."""
from pathlib import Path
s=Path('build/cec.inc').read_text()
s=s.replace("f[0] += fit[i];","f[0] += fit[i]; parts[i]=fit[i];").replace("f[0]=f[0]+w[i]/w_sum*fit[i];","f[0]=f[0]+w[i]/w_sum*fit[i]; parts[i]=w[i]/w_sum;")
Path('build/diag.inc').write_text('double parts[6];\n'+s)
s=Path('src/judge.cpp').read_text().replace('cec.inc','diag.inc')
s=s.replace('    std::cout<<fe', '''    raw(incumbent);
    for(int i=0;i<6;i++) std::cerr<<std::setprecision(4)<<parts[i]<<" ";
    std::cerr<<"\\n";
    std::cout<<fe''')
Path('build/diag.cpp').write_text(s)
