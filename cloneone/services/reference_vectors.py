"""Offline, checksum-verified public reference vectors for CloneOne Stage 7.

The compressed strings are exact uppercase sequence records retrieved from NCBI
Nucleotide on 2026-08-28.  They are application reference data, never user data.
"""

from __future__ import annotations

import base64
import hashlib
import zlib
from dataclasses import dataclass


@dataclass(frozen=True)
class ReferenceVector:
    accession: str
    name: str
    description: str
    host: str
    vector_type: str
    length: int
    sha256: str
    packed_sequence: str
    source_url: str
    accessed_on: str = "2026-08-28"
    redistribution_status: str = "redistributable"
    licence_note: str = (
        "NCBI molecular database data are public-domain-like database records under the "
        "NCBI data usage policy; third-party annotations may have separate rights."
    )

    def sequence(self) -> str:
        sequence = zlib.decompress(base64.b85decode(self.packed_sequence)).decode("ascii")
        if len(sequence) != self.length:
            raise RuntimeError(f"Bundled {self.accession} length verification failed.")
        if hashlib.sha256(sequence.encode("ascii")).hexdigest() != self.sha256:
            raise RuntimeError(f"Bundled {self.accession} checksum verification failed.")
        return sequence


_PBR322 = (
    'c-mE$QL@}H2n5eY@xcYS|5;+XN1G(|vg@@i1j8_(-QKR9-JR;1-mSaQQ(OG}zIJ+M>t4EteOL9}{_cO@J$K{#|9y'
    'AQXX{&Vk9p|o)+V3d^?UU`duQ&QTX*;Q{7l~--)(koFXq-R-kf_F{1$v4`hIs>XZjY;dDD1_4~50KP`~dBVB1?bG'
    'WYYdeU{E0%r+R@*8X80n>@iR?$&MHcy(Xjg8|9&qVADf+*%?gmcr_Q;f2FKTo)JE`~Wcn1jEfWd;|C8+v&4ZXZoN'
    'L3tSxWA5kFLEjUB6*!N(^Lwz_~=jy$KrNajB!7jL)4FAC7=s=pj3y?V@V-oIt=un5&67%Qp{W#B7xJmjM=I*UJQ='
    'ynXKnndjKMAeF2eMSq*Z}VR5SOGMFvqcnD|ky$@VLN&4{u3;272DRY@P8n(vb+32n(S;AQ6e|Pb_ltwrTV8J*l3*'
    'JKl?=qV}bD!Xnc>x&rUUjb!@9H~dajxoOAR)Cz~xP3Gi_uv;C^fw2loc5D&0Y^L6yVqA3Kfo0hCZFdXFIB{137to'
    '0s81%kUk2Y9==RS0Tg#O&9L~8NM0In<wL8J*`bY-*f=|{1}eO{WVmmdzv6?-01RPDuoS^1Ut1tN}vRun9o=-g#f!'
    's_%rrdAavMCBC|nU=1WkoPBqT<J)5TO52x@T`RklUf<%1*r=m1g=Sia;iW08p#M<8lV?6sG9th<h;vZMg<X*_^kr'
    '7&?(Aty@5r;aw@{=C1+1P=sKt$8-P!}UO)(Idyog}3GZH=o#m<&!<idju7T!A`#*(-{e~{K2z+Hp6A-@C`7TrR&R'
    '&??7a7RgYMLFaU1~^;!DtH*co(!J4KOSEK6qTbbZ@~NrB8gV$4Hk%E#%&wyCMw6>TX%}BA)FhYaT~km?BOkPWn73'
    'O)6<DB;rclV*y=nh6M!`9$E>Fe5wg!qAJb+YQ>uxTVX}R<;INdCRa+kB~oVB&OUVWT1`7|lzc&K99P8H9Z`+8qdf'
    'X$s4=F*&btGFgY0|ac%!g&)HA{k7WM}P(2{JMUeqk)$b!qdEt3r#b?o#NWo7(IK~z*E%yV)7cR7$}>)nY6rZG^R8'
    'LZ@(rP5(?VadrQ%}Vgb=|%EOR5X_<qwEaUe&)EaL45))3OJ*bW1PKVw6IY`>$NkkKpRILACT=0W4DBpB9froN)J@'
    'A-`KHc9Dq7Qp8QKEa`$qmsNWocsBW~JCs2MIEizlF)b)OBiup;ctr(%J--tw(#|Cmh3$lH(RB-0VsSGKncAJRboY'
    'MOQVeNn&4Z$?M+ELlKlo?u+L0dy??mrFy?eJmAIB8U*$p*jnLZ?@)tF&dikyIwe=3SAe=EwlAjmCM@A?KeBR-J!4'
    'c+8NUpp{#l;|1tY%xJWec;rcF=*t{pl-xA>(5G!a90OJYrB9@HQroJPG^>{=D|gT^cUoIDSxNiciGm=Hk=)Go^qY'
    'G6elMFLYum2r%=Z#8n}L8aHl$_jDVtZ@8A)d(w-^aP$0OY9e`S!FT6*3hk9E#~Ig{+9^n@X799zl0xqPT|JCP${k'
    '4bQ3NmpDe(wukZk`0HE)po$yN#Dcu9Kq0gPoW;JR!?$f<3wTWU#I^vCe_j50>+NVgONEouqb>yMvBv2BI9j5sVv8'
    '>VPWM&`jU;7zj@0ubX5*WY+$u|;(VPhrShAm(~;NtE*WN$&Nx!h*%I}A1>_t_N8gOGk!dE%*F-XSs1BLGU#%0o?K'
    'x9RnL0v5kJAh7E_eGfp)CDKZF;D$cmAXxN=?HiFRL;enc8xA6-!1Qi}1nNmHveY*r43sW8RyR(yX-T_*Nc|>^P3E'
    'Soj0_`ov5'
)

_PUC19 = (
    'c-mE#+jZqY2n1u}@IeCPAInZxp|$PnYfGaU9!=9|d-B=cp4qAQ>&5%&-p>8|>~zh$?f0<UlI6FwlTBOidU8BF-j>'
    'd;EWZ1<^{wHi+4k(ebKh0|Jwy3EGrckLZYrBK6epEX-Y1dtd+4q;)c3T9fLKm6+5Gc_5Z=YR+V5ZCHBVzZ0Zkcb2'
    '}S|~gB*DdpRF7<)>u#A@wgbO@@%|gE!l8jf^WbpU<-bv6pR6rC(mL$fpZQ6cI*=axo0=7zz3HtlF!&?DGrtp@wop'
    'H%0f)VdMcBrls45Z+%^E@HW?6K@*m3dE-LJZxu8+nNwy2-K$*3r=#Brfypk!``yqHole7SoOoTlknGDDbFfqO+03'
    'x5W^4bl94=l=}fp7}}JkV8V9(K&(0(s;~FejWM@&O|AE)Vyg%WP=N$;zQ&U95a+LjMGtZo<Z%#VAlHbAlv+;G<dK'
    'Ec}FpL=<+^**}BSE;phKT!6kDhc|#%6nd{Bi6}-mdBuud5$Az~YQmc&62KDUi3Ur;9y4W!%#jbmmuU}eXFgxi`gl'
    '3l{85R8XprKbAVUFw9ZluYr21}hJQ(dN8q_|a5}ysdR5?+^L%2+$(wRog4w}uf!@j+Y57fj>XT(q)Y8Kzd7p{09u'
    'hf@sU(#&A^ZFyxt1h8a8ZPTtCE~`lRE#AGRCJA6Jr)K|D&iClQ39MjjTrrG|8kJ6B(H}>H)JPh-BQ$}6^Y`Lym7T'
    '(7za%bqUr{PY;}M1L1>vD#r%o?>y<@t=xry6G^?*rcJ3h8dRhpf#-1GSocuGgx(^*{f;Ppi%24!G%cf5W>E-$gLA'
    '_MpWO`zXp%c3O)NsEsh*FBqto?GdG0AWI%y$Sag{5eN1ijW1hGQdn-xzD#hXDgN-zcI8B@gouC#!Thuvf0iVPw_m'
    '$5=P(n`VsBxhVpxR_VMpRMMF%OG#Fm36Cud8J3!lJqtE4yHEIdj1)VAJ{fQGxz0isc%S%~u-~jl59&m~N;%Jn8H8'
    ';NWx%(OuT_Mu_GHrc0vp2eAt#baoh?z{uYsr=oq~GGsWI#M86s*`sSdt2ePtPvzc-PTp7~86C0P93Yf>>-#-!u>N'
    'NsuOFZ=yuztl8rvRReclc{9_I%&rdZxenn(!#vMG*zW`yQd~}KQD4OthCt9U^Ka%IPd&F0=Mv5'
)


REFERENCE_VECTORS = {
    "J01749.1": ReferenceVector(
        accession="J01749.1",
        name="pBR322",
        description="Cloning vector pBR322, complete sequence",
        host="Bacterium",
        vector_type="Plasmid",
        length=4361,
        sha256="536042a7485bdabdf49c4d21a306213a098d77d19bdba57a1c6adc76ce2b8372",
        packed_sequence=_PBR322,
        source_url="https://www.ncbi.nlm.nih.gov/nuccore/J01749.1",
    ),
    "L09137.2": ReferenceVector(
        accession="L09137.2",
        name="pUC19",
        description="Cloning vector pUC19c, complete sequence",
        host="Bacterium",
        vector_type="Plasmid",
        length=2686,
        sha256="8a205af08518dae1b0045c7b098986dca18824ef654e75233603602ab89cad04",
        packed_sequence=_PUC19,
        source_url="https://www.ncbi.nlm.nih.gov/nuccore/L09137.2",
    ),
}


def reference_vector(accession: str) -> ReferenceVector:
    try:
        return REFERENCE_VECTORS[str(accession)]
    except KeyError as exc:
        raise KeyError(f"Unknown bundled reference vector: {accession}") from exc


def validate_reference_vectors() -> dict[str, dict[str, str | int]]:
    """Reconstruct every packaged vector and return its verified manifest."""
    return {
        accession: {
            "name": vector.name,
            "length": len(vector.sequence()),
            "sha256": vector.sha256,
        }
        for accession, vector in REFERENCE_VECTORS.items()
    }
