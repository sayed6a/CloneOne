"""Build-time, offline translation of application strings, never user inputs.

Usage: python scripts/build_ui_catalogues.py MODEL_ROOT
Needs ctranslate2 and sentencepiece in the build environment only. MODEL_ROOT
contains de/ and zh/ OPUS-MT CTranslate2 models with source.spm and target.spm.
Review generated translations before release; curated corrections take priority.
"""
import ast
import json
import re
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]


def strings():
    found=set()
    files=list((ROOT/'cloneone').rglob('*.py'))+[ROOT/'cloneone'/'legacy'/'expression_architecture.py']
    for path in files:
        if path.name in {'i18n.py','preferences.py'}: continue
        tree=ast.parse(path.read_text(encoding='utf-8'))
        docs={id(n.value) for n in ast.walk(tree) if isinstance(n,ast.Expr) and isinstance(n.value,ast.Constant)}
        for node in ast.walk(tree):
            value=''
            if isinstance(node,ast.Constant) and isinstance(node.value,str) and id(node) not in docs:
                value=node.value
            elif isinstance(node,ast.JoinedStr):
                pieces=[];i=0
                for part in node.values:
                    if isinstance(part,ast.Constant): pieces.append(str(part.value))
                    else: pieces.append('{p'+str(i)+'}');i+=1
                value=''.join(pieces)
            if not value or len(value)>3000 or any(x in value for x in ('<style','<script','import ','def ','data:image/','@media','font-family:')): continue
            if not re.search(r'[a-z]{2}',value) or value.startswith(('http','/','SELECT ','CREATE ')): continue
            if re.fullmatch(r'[a-z0-9_./:-]+',value): continue
            if '<' in value and '>' in value:
                found.update(m.strip() for m in re.findall(r'>([^<>]+)<',value) if re.search(r'[a-z]{2}',m))
            else: found.add(value)
    for value in list(found):
        if '\n' in value and re.search(r'(?m)^\s*(?:#{1,6}\s|[-•*]\s)',value):
            found.update(line.strip() for line in value.splitlines() if line.strip())
    for value in list(found):
        heading=re.match(r'^(#{1,6}\s+|[-•]\s+)(.+)$',value)
        if heading: found.add(heading[2])
    return sorted(found)


def biological_terms(source,target,language):
    """Review corrections for recurring general-language MT errors in this UI."""
    if re.search(r'\bexpression\b',source,re.I) and 'regular expression' not in source.lower():
        if language=='de':
            target=re.sub(r'Ausdrücke[n]?', 'Expressionen',target)
            target=re.sub(r'Ausdrucks?', 'Expression',target)
        else: target=target.replace('表达式','表达')
    if re.search(r'\bhost\b',source,re.I) and language=='zh':
        for term in ('东道主','主机','主持人'): target=target.replace(term,'宿主')
    if re.search(r'\bsequence\b',source,re.I):
        target=target.replace('Reihenfolge','Sequenz') if language=='de' else target.replace('顺序','序列')
    if language=='de':
        target=target.replace('Übersetzungstabelle','Translationstabelle').replace('Sequenzbildschirm','Sequenzscreening').replace('CDS-Bildschirm','CDS-Prüfung')
    elif 'vector' in source.lower():
        target=target.replace('矢量','载体')
    return target


def main():
    import ctranslate2
    import sentencepiece as sp
    model_root=Path(sys.argv[1]); source=strings()
    correction_path=ROOT/'cloneone/data/ui_curated.json'
    curated=json.loads(correction_path.read_text(encoding='utf-8'))
    for language in ('de','zh'):
        path=model_root/language
        encoder=sp.SentencePieceProcessor(model_file=str(path/'source.spm'))
        decoder=sp.SentencePieceProcessor(model_file=str(path/'target.spm'))
        model=ctranslate2.Translator(str(path),device='cpu',compute_type='int8',intra_threads=4)
        # encoder, decoder and model bound explicitly: the loop rebinds them.
        def translate_many(items,encoder=encoder,decoder=decoder,model=model):
            tokens=[]; counts=[]
            for text in items:
                encoded=encoder.encode(text,out_type=str)
                chunks=[encoded[i:i+240]+['</s>'] for i in range(0,len(encoded),240)] or [['</s>']]
                counts.append(len(chunks)); tokens.extend(chunks)
            predictions=model.translate_batch(tokens,beam_size=2,max_input_length=500,max_decoding_length=500)
            decoded=[decoder.decode(p.hypotheses[0]) for p in predictions]
            out=[];cursor=0
            for count in counts:
                out.append(' '.join(decoded[cursor:cursor+count]));cursor+=count
            return out
        destination=ROOT/'cloneone/data'/('ui_'+language+'.json')
        result=json.loads(destination.read_text(encoding='utf-8')) if destination.exists() else {}
        correction=curated[language]
        pending=[v for v in source if v not in result and v not in correction]
        for offset in range(0,len(pending),24):
            batch=pending[offset:offset+24]
            translated=translate_many(batch)
            for original,item in zip(batch,translated):
                value=item
                placeholders=re.findall(r'\{p\d+\}',original)
                # Keep all dynamic data intact; reject a broken template.
                if any(value.count(p)!=original.count(p) for p in placeholders):
                    parts=re.split(r'(\{p\d+\})',original)
                    literals=[p for p in parts if p and not re.fullmatch(r'\{p\d+\}',p)]
                    outputs=translate_many(literals)
                    mapped=dict(zip(literals,outputs))
                    value=''.join(mapped.get(p,p) for p in parts)
                result[original]=value
            result.update(correction)
            destination.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
            print(language,min(offset+24,len(pending)),len(pending),flush=True)
        result={source:biological_terms(source,target,language) for source,target in result.items()}
        result.update(correction)
        destination.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print('Catalogues built; review scientific terminology and labels before release.',flush=True)


if __name__=='__main__': main()
