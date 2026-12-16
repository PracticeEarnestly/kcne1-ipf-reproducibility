"""Download manifest-listed public deposited count files; never auto-run analysis.

Existing files are not overwritten. Large matrices are deliberately excluded
from Git. Supply --fetch to enable network writes, --extract for safe tar extraction.
"""
from pathlib import Path
import argparse,csv,hashlib,json,tarfile,urllib.request
ROOT=Path(__file__).resolve().parents[2]

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fetch',action='store_true');p.add_argument('--extract',action='store_true')
    p.add_argument('--accession',action='append');p.add_argument('--filename',action='append')
    p.add_argument('--dest',type=Path,default=ROOT/'data/raw')
    args=p.parse_args();rows=list(csv.DictReader((ROOT/'data/RAW_DATA_MANIFEST.tsv').open(),delimiter='\t'))
    records=[]
    for row in rows:
        if args.accession and row['accession'] not in args.accession:continue
        if args.filename and row['filename'] not in args.filename:continue
        path=args.dest/row['accession']/row['filename']
        print(row['accession'],row['filename'],row['url'])
        if not args.fetch:continue
        path.parent.mkdir(parents=True,exist_ok=True)
        if not path.exists():
            tmp=path.with_name(path.name+'.partial')
            if tmp.exists():raise FileExistsError(f'Inspect previous partial download: {tmp}')
            with urllib.request.urlopen(row['url'],timeout=120) as source,tmp.open('xb') as target:
                while True:
                    chunk=source.read(1024*1024)
                    if not chunk:break
                    target.write(chunk)
            if row['local_size_bytes'] and tmp.stat().st_size!=int(row['local_size_bytes']):
                raise ValueError(f'File size changed: {tmp}; investigate source version')
            if row['sha256'] and digest(tmp)!=row['sha256']:raise ValueError(f'Checksum mismatch: {tmp}')
            tmp.rename(path)
        if row['sha256'] and digest(path)!=row['sha256']:raise ValueError(f'Existing file checksum mismatch: {path}')
        records.append({'accession':row['accession'],'filename':path.name,'bytes':path.stat().st_size,'sha256':digest(path)})
        if args.extract and path.suffix=='.tar':
            dest=path.parent/'extracted';dest.mkdir(exist_ok=True)
            with tarfile.open(path) as tar:
                for member in tar.getmembers():
                    target=(dest/member.name).resolve()
                    if not target.is_relative_to(dest.resolve()) or not (member.isfile() or member.isdir()):
                        raise ValueError(f'Unsafe tar member: {member.name}')
                    if target.exists():continue
                    tar.extract(member,path=dest)
    if args.fetch:
        (args.dest/'download_receipt.json').write_text(json.dumps(records,indent=2)+'\n')

if __name__=='__main__':main()
