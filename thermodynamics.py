import itertools
import primer3
from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt
from iupac import expand_iupac
class Thermo:
    def __init__(self, dnac = 25, c_na = 0, c_k = 50, c_mg = 2, c_dntp = 0.8, c_tris = 10, c_dmso = 0, c_fmd = 0):
        self.dnac = dnac #in nM
        self.c_na = c_na #in mM
        self.c_k = c_k #in mM
        self.c_mg = c_mg #in mM
        self.c_dntp = c_dntp #in mM
        self.c_tris = c_tris #in mM
        self.c_dmso = c_dmso #in %
        self.c_fmd = c_fmd #in %
    def melting_point(self, dna):
        melt_p = mt.Tm_NN(
            seq = dna,
            dnac1 = self.dnac,
            Na = self.c_na,
            K = self.c_k,
            Tris = self.c_tris,
            Mg = self.c_mg,
            dNTPs = self.c_dntp,
            strict = False
        )
        if self.c_dmso != 0 and self.c_fmd != 0:
            melt_p_corr = mt.chem_correction(
                melting_temp = melt_p,
                DMSO = self.c_dmso,
                fmd = self.c_fmd
            )
        else: 
            melt_p_corr = melt_p
        return float(melt_p_corr)
    def check_hairpins(self,dna):
        if len(dna) >= 60:
            max_tm = 0
            result = None
            for seq in expand_iupac(dna):
                res = primer3.calc_hairpin(seq) 
                if res.structure_found and res.tm > 35 and res.tm > max_tm:
                    result = res
                    max_tm = res.tm
            return f'{result.structure}, dG = {result.dg}, Tm = {result.tm}'
    def check_homodimer(self,dna):
        min_dg = min(primer3.calc_homodimer(seq) for seq in expand_iupac(dna))
        if min_dg and min_dg/1000 < -7.0:
            return f'Found homodimer dG = {min_dg/1000}:.1 kcal/mol'