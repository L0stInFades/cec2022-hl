import concurrent.futures as cf, itertools, subprocess, pathlib,sys
def info(z):
    f,d,i=z
    run=subprocess.run([str(pathlib.Path("build/diag").resolve()),str(d),str(f),str(10+i),str(i*2220),sys.argv[1]],cwd="vendor/CEC2022/C-Code",text=True,capture_output=True,check=True)
    return f'{d:2} {f:2} {i}  {float(run.stdout.split(",")[1]):9.4g}  '+run.stderr.splitlines()[-1]
with cf.ThreadPoolExecutor(7) as ex:
    for line in ex.map(info,itertools.product(map(int,sys.argv[2:]),[10,20],range(4))):
        print(line,flush=True)
