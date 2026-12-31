"""Local UI catalogues; no sequence or user text is sent for translation.

Widget values and stable keys remain canonical. Only presentation strings from
the shipped catalogue are localized. Session preferences live outside resets.
"""
import json
import re
from functools import lru_cache
from pathlib import Path

import streamlit as _st


@lru_cache(maxsize=2)
def _catalog(language):
    path=Path(__file__).parents[1]/'data'/('ui_'+language+'.json')
    return json.loads(path.read_text(encoding='utf-8')) if path.exists() else {}


@lru_cache(maxsize=2)
def _templates(language):
    out=[]
    for source,target in _catalog(language).items():
        placeholders=re.findall(r'\{p\d+\}',source)
        if not placeholders or len(re.sub(r'\{p\d+\}','',source).strip())<8: continue
        if any(target.count(p)!=source.count(p) for p in placeholders): continue
        pattern=re.escape(source)
        for placeholder in dict.fromkeys(placeholders):
            pattern=pattern.replace(re.escape(placeholder),'(.+?)',1)
        out.append((len(source)-len(placeholders)*4,re.compile('^'+pattern+'$',re.DOTALL),placeholders,target))
    return sorted(out,key=lambda x:x[0],reverse=True)


def translate(value, language=None):
    if not isinstance(value,str): return value
    language=language or _st.session_state.get('cloneone_language','en')
    if language not in {'de','zh'} or not value: return value
    if len(value)>10000: return value
    if '<style' in value or '<script' in value or value.startswith('data:'): return value
    if re.search(r'<(?:div|span|p|h\d|mark)\b',value):
        return re.sub(r'>([^<>]+)<',lambda m:'>'+translate(m[1],language)+'<',value)
    if '\n' in value and re.search(r'(?m)^\s*(?:#{1,6}\s|[-•*]\s)',value):
        return '\n'.join(translate(line,language) for line in value.split('\n'))
    heading=re.match(r'^(#{1,6}\s+|[-•]\s+)(.+)$',value)
    if heading: return heading[1]+translate(heading[2],language)
    catalogue=_catalog(language)
    if value in catalogue: return catalogue[value]
    stripped=value.strip()
    if stripped in catalogue:
        return value.replace(stripped,catalogue[stripped],1)
    for _,pattern,placeholders,target in _templates(language):
        match=pattern.fullmatch(value)
        if match:
            parts=dict(zip(placeholders,match.groups()))
            # parts bound explicitly: the loop rebinds it on the next pass.
            return re.sub(r'\{p\d+\}',lambda m,parts=parts:parts.get(m[0],m[0]),target)
    if '\n' in value:
        return '\n'.join(translate(line,language) for line in value.split('\n'))
    return value


_LABEL_METHODS={'title','header','subheader','markdown','caption','text','info','warning','error','success',
    'button','download_button','link_button','checkbox','toggle','radio','selectbox','multiselect','pills',
    'segmented_control','text_input','text_area','number_input','slider','select_slider','file_uploader',
    'date_input','time_input','metric','expander','popover','spinner','status','form_submit_button'}
_CHOICE_METHODS={'radio','selectbox','multiselect','pills','segmented_control','select_slider'}
_PRESERVE_COLUMNS={'Sequence','Coding DNA','Region sequence','DNA','Protein','Name','name','sequence',
                   'display_name','organism','source','accession','label','id','comment_id'}


def _identity_label(label):
    return bool(re.search(r'\b(name|organism|accession|identifier|sequence|host|gene|source)\b',str(label).replace('_',' ').casefold()))


def _table(value):
    if _st.session_state.get('cloneone_language','en') == 'en': return value
    import pandas as pd
    if isinstance(value,list) and value and all(isinstance(r,dict) for r in value):
        value=pd.DataFrame(value)
    if not isinstance(value,pd.DataFrame): return value
    out=value.copy()
    for index,column in enumerate(out.columns):
        series=out.iloc[:,index]
        if str(column) not in _PRESERVE_COLUMNS and not _identity_label(column) and series.dtype.kind in {'O','U','S'}:
            out.isetitem(index,series.map(lambda x:translate(x) if isinstance(x,str) else x))
    out.columns=[translate(str(c)) for c in out.columns]
    return out


class _UI:
    def __init__(self,target): self._target=target
    def __enter__(self): self._target.__enter__(); return self
    def __exit__(self,*args): return self._target.__exit__(*args)
    def __getattr__(self,name):
        if name=='literal': return self._target.write
        obj=getattr(self._target,name)
        if name=='sidebar': return _UI(obj)
        if not callable(obj) or name in {'cache_data','cache_resource','fragment','dialog'}: return obj
        def call(*args,**kwargs):
            args=list(args)
            original_label=args[0] if args else kwargs.get('label','')
            if name in _LABEL_METHODS:
                if args: args[0]=translate(args[0])
                elif 'label' in kwargs: kwargs['label']=translate(kwargs['label'])
                for key in ('help','placeholder'):
                    if key in kwargs: kwargs[key]=translate(kwargs[key])
            if name=='write': args=[translate(v) if isinstance(v,str) else v for v in args]
            if name=='metric' and not _identity_label(original_label) and len(args)>1 and isinstance(args[1],str): args[1]=translate(args[1])
            if name in _CHOICE_METHODS:
                formatter=kwargs.get('format_func',str)
                language=_st.session_state.get('cloneone_language','en')
                kwargs['format_func']=lambda value:translate(formatter(value),language)
            if name=='tabs' and args: args[0]=[translate(x) for x in args[0]]
            if name in {'dataframe','table'} and args: args[0]=_table(args[0])
            if name=='download_button':
                # CloneOne for Mac keeps tool files in the library instead of downloading them.
                from cloneone.desktop_bridge import desktop_mode
                if desktop_mode():
                    from cloneone.ui.desktop_results import save_to_library_button
                    return save_to_library_button(self._target,args,kwargs)
            result=obj(*args,**kwargs)
            if name in {'columns','tabs'}: return [_UI(item) for item in result]
            if name in {'container','expander','form','empty','popover','status'}: return _UI(result)
            return result
        return call


st=_UI(_st)
