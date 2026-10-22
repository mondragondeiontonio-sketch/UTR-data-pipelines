"""Label-free fixed-pilot reproduction: prepare supplied IDs, plan budgets, score."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import numpy as np
from .core import fit_counts, huffman_lengths, tokenize, unique_train

FOLDS = (0, 3, 7)
HERE = Path(__file__).resolve().parent
PROTOCOL = json.loads((HERE/'protocol.json').read_text())


def file_sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()


def canonical(seq):
    seq=seq.upper().replace('T','U')
    if not seq or set(seq)-set('ACGU'):raise ValueError('Only nonempty ACGU/T sequences are accepted')
    return seq


def read_csv(path):
    opener=gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt',encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)


def make_data(sequences,outer):
    if not sequences or len(sequences)!=len(outer):raise ValueError('Aligned nonempty sequence/fold columns required')
    seqs=[canonical(x) for x in sequences];raw_outer=np.asarray(outer)
    if not np.isin(raw_outer,np.arange(10)).all() or set(raw_outer.tolist())!=set(range(10)):
        raise ValueError('All ten existing outer identities 0..9 are required; never substitute a three-way split')
    assignment=raw_outer.astype(np.int8);owner={}
    for s,k in zip(seqs,assignment):
        if owner.setdefault(s,int(k))!=int(k):raise ValueError('Exact canonical sequence crosses outer folds')
    lengths=np.asarray([len(s) for s in seqs],dtype=np.int32)
    codes=np.zeros((len(seqs),int(lengths.max())),dtype=np.uint8);lut={b:i for i,b in enumerate('ACGU',1)}
    for i,s in enumerate(seqs):codes[i,:len(s)]=[lut[b] for b in s]
    return {'codes':codes,'lengths':lengths,'outer':assignment}


def load_input(path):
    sequences=[];outer=[]
    for row in read_csv(path):
        if 'sequence' not in row or 'outer_fold' not in row:
            raise ValueError('Require sequence,outer_fold; fold in fold_k.csv.gz is only the file evaluation index')
        sequences.append(row['sequence']);outer.append(int(row['outer_fold']))
    return make_data(sequences,outer)


def capacities(data):
    return {str(k):int((data['lengths'][unique_train(data,k)]//6).sum()) for k in FOLDS}


def score_data(data,dataset_uid,category,budget):
    if type(budget) is not int or budget<=0 or budget>PROTOCOL['budget_cap']:
        raise ValueError('A positive frozen category token budget <= 1000000 is required')
    if min(capacities(data).values())<budget:raise ValueError('Insufficient unique training tokens; never upsample')
    tokens,nt=tokenize(data['codes'],data['lengths']);rows=[]
    for k in FOLDS:
        train=unique_train(data,k);seed=PROTOCOL['seed']+k
        counts,nseq=fit_counts(tokens,nt,train,budget,seed);lens=huffman_lengths(counts,PROTOCOL['smoothing'])
        test=np.flatnonzero(data['outer']==k);valid=test[nt[test]>0]
        mask=np.arange(tokens.shape[1])[None,:]<nt[valid,None]
        bits=(lens[tokens[valid]]*mask).sum(1);bpn=bits/(6*nt[valid]);cr=bpn/2
        rows.append(dict(dataset_uid=dataset_uid,category=category,fold=k,
            compression_bits_per_nt=float(bpn.mean()) if len(valid) else None,
            compression_ratio=float(cr.mean()) if len(valid) else None,
            compression_method='heldout-nonoverlap-6mer-Huffman-add1-budget',
            token_weighted_bits_per_nt=float(bits.sum()/(6*nt[valid].sum())) if len(valid) else None,
            codebook_train_tokens=budget,codebook_train_unique_sequences=nseq,
            outer_train_unique_available=len(train),test_sequences_valid=len(valid),
            test_sequences_short=len(test)-len(valid),compression_token_budget=budget,
            compression_seed=seed,compression_smoothing=PROTOCOL['smoothing'],
            compression_protocol_version=PROTOCOL['version'],
            status='COMPLETE' if len(valid) else 'UNDEFINED_METRIC'))
    b=[r['compression_bits_per_nt'] for r in rows if r['compression_bits_per_nt'] is not None]
    summary=dict(dataset_uid=dataset_uid,category=category,
        compression_bits_per_nt=float(np.mean(b)) if len(b)==3 else None,
        compression_ratio=float(np.mean(b)/2) if len(b)==3 else None,
        fold_variability=float(np.std(b,ddof=1)) if len(b)==3 else None,
        compression_token_budget=budget,status='COMPLETE' if len(b)==3 else 'UNDEFINED_METRIC')
    return summary,rows


def prepare(fold_dir,output):
    """Assemble ten supplied test identities, without creating a new split."""
    sequences=None;outer=None
    for k in range(10):
        seq=[];test=[]
        for i,row in enumerate(read_csv(Path(fold_dir)/f'fold_{k}.csv.gz')):
            if int(row['fold'])!=k:raise ValueError('fold must equal the file evaluation index')
            seq.append(canonical(row['sequence']))
            if row['set'] not in {'train','val','test'}:raise ValueError('Unknown supplied role')
            if row['set']=='test':test.append(i)
        if sequences is None:sequences=seq;outer=np.full(len(seq),-1,dtype=np.int8)
        elif sequences!=seq:raise ValueError('Sequence row order differs across fold files')
        if (outer[test]!=-1).any():raise ValueError('Row is test in more than one supplied fold')
        outer[test]=k
    if (outer<0).any():raise ValueError('Incomplete supplied outer identity')
    make_data(sequences,outer)
    output=Path(output)
    if output.exists():raise FileExistsError('Output must be a new file')
    output.parent.mkdir(parents=True,exist_ok=True);opener=gzip.open if str(output).endswith('.gz') else open
    with opener(output,'wt',encoding='utf-8',newline='') as f:
        w=csv.writer(f);w.writerow(['sequence','outer_fold']);w.writerows(zip(sequences,outer.tolist()))
    return len(sequences)


def plan(manifest):
    manifest=Path(manifest);items=json.loads(manifest.read_text());budgets={};records=[];seen=set()
    for item in items:
        if item['dataset_uid'] in seen:raise ValueError('Duplicate dataset_uid')
        seen.add(item['dataset_uid']);path=Path(item['input'])
        if not path.is_absolute():path=manifest.parent/path
        cap=capacities(load_input(path));category=item['category']
        budgets[category]=min(budgets.get(category,PROTOCOL['budget_cap']),min(cap.values()),PROTOCOL['budget_cap'])
        records.append({'dataset_uid':item['dataset_uid'],'category':category,'capacities':cap,'input_sha256':file_sha(path)})
    return {'budgets':budgets,'cap':PROTOCOL['budget_cap'],
        'rule':'minimum unique-sequence training-token capacity across declared category tasks and selected folds; no replacement',
        'protocol_version':PROTOCOL['version'],'datasets':records}


def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    q=sub.add_parser('prepare');q.add_argument('--fold-dir',required=True);q.add_argument('--output',required=True)
    q=sub.add_parser('plan');q.add_argument('--inputs',required=True);q.add_argument('--output',required=True)
    q=sub.add_parser('score');q.add_argument('--input',required=True);q.add_argument('--dataset-uid',required=True);q.add_argument('--category',required=True);q.add_argument('--budgets',required=True);q.add_argument('--output',required=True)
    a=p.parse_args()
    if a.command=='prepare':print(json.dumps({'rows':prepare(a.fold_dir,a.output),'new_split_created':False}));return
    output=Path(a.output)
    if output.exists():raise FileExistsError('Use a new output path')
    if a.command=='plan':
        result=plan(a.inputs);output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'categories':len(result['budgets']),'new_split_created':False}));return
    budgets=json.loads(Path(a.budgets).read_text())['budgets'];budget=budgets[a.category]
    summary,folds=score_data(load_input(a.input),a.dataset_uid,a.category,budget);output.mkdir(parents=True)
    metadata={'summary':summary,'input_sha256':file_sha(a.input),'protocol_sha256':file_sha(HERE/'protocol.json'),
        'selected_original_outer_folds':list(FOLDS),'label_values_used':False,'row_level_outputs_written':False}
    (output/'summary.json').write_text(json.dumps(metadata,indent=2)+'\n')
    with (output/'folds.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(folds[0]));w.writeheader();w.writerows(folds)
    print(json.dumps({'status':summary['status'],'dataset_uid':a.dataset_uid,'compression_bits_per_nt':summary['compression_bits_per_nt'],'compression_ratio':summary['compression_ratio']}))


if __name__=='__main__':main()
