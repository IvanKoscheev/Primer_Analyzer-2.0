import re
from Bio.SeqUtils import gc_fraction
from thermodynamics import Thermo
t = Thermo()
class Seq_Recom:
#FOR PRIMERS:
    def primer_len(self,dna):
        if len(dna) < 15:
            return f'Primer too small ({len(dna)}), recomended length: 15-45 nucleotides'
        elif len(dna) > 45:
            return f'Primer too long ({len(dna)}), recomended length: 15-45 nucleotides'
    def primer_t_diff(self,current_tm,target_tm=60):
        current_tm = round(current_tm,2)
        if current_tm < (target_tm - 2):
            return f"Warning: Primer Tm ({current_tm}) is too low."
        elif current_tm > (target_tm + 2):
            return f"Warning: Primer Tm ({current_tm}) is too high."
#FOR PROBES AND PRIMERS:
    def degen_nucl(self,dna):
        dna = str(dna)
        weight_deg_nucl = sum(dna.count(c) for c in 'RYSWKM') * 2 + sum(dna.count(c) for c in 'BDHV') * 3 + dna.count('N') * 4
        if weight_deg_nucl > 6:
            return 'A lot of degenerative nucleotides. Сalculations are not carried out'
    def gc_content(self, dna):
        return f'{gc_fraction(dna) * 100:.1f}'
    def poly_sites_search(self,dna):
        dna = str(dna)
        '''Find polynucleotide sites'''
        poly_sites = []
        if re.search(r'([A-Z])\1{3,}', dna):
            poly_sites.append("polynucleotide")
        if re.search(r'([A-Z]{2})\1{2,}', dna):
            poly_sites.append("polyDInucleotide")
        if re.search(r'([A-Z]{3})\1{2,}', dna):
            poly_sites.append("polyTRInucleotide")
        if poly_sites:
            return f"found {', '.join(set(poly_sites))} site(s)."
    def tail_gc(self, dna):
        dna = str(dna)
        tail = dna[-5:]
        gc_count = sum(tail.count(c) for c in 'GC')
        if gc_count > 3:
            return 'Very sticky tail!'
        elif gc_count == 0:
            return 'Very weak tail!'
    def terminal_t_check(self, dna):
        dna = str(dna)
        if dna[-1] == 'T':
            return 'Avoid thymine (T) at the 3\' end'
    def gc_clamp_check(self, dna):
        dna = str(dna)
        gc_count = sum(dna[-2:].count(c) for c in 'GC')
        if gc_count == 0:
            return 'No GC clamp at 3\' end'
#FOR PROBES:
    def g_probe(self, dna):
        dna = str(dna)
        if dna[0] == 'G':
            return 'Guanine dampens the signal'
    def probe_len(self,dna):
        if len(dna) < 18:
            return f'Probe too small ({len(dna)}), recomended length: 18-30 nucleotides'
        elif len(dna) > 30:
            return f'Probe too long ({len(dna)}), recomended length: 18-30 nucleotides'
    def probe_t_diff(self,current_tm,target_tm=70):
        current_tm = round(current_tm,2)
        if current_tm < target_tm:
            return f"Warning: Probe Tm ({current_tm}) is low. Risk of low signal!"
        elif current_tm > (target_tm + 5):
            return f"Warning: Probe Tm ({current_tm}) is very high."
#TOTAL:
    def check_warnings(self, dna, mode):
        raw_warnings = [
            self.poly_sites_search(dna),
            self.tail_gc(dna),
            self.terminal_t_check(dna),
            self.gc_clamp_check(dna),
            self.degen_nucl(dna)
        ]
        if mode == 1: #primers
            raw_warnings.append(self.primer_len(dna))
            raw_warnings.append(self.primer_t_diff(t.melting_point(dna)))
        elif mode == 2: #probes
            raw_warnings.append(self.probe_len(dna))
            raw_warnings.append(self.g_probe(dna))
            raw_warnings.append(self.probe_t_diff(t.melting_point(dna)))
        return [w for w in raw_warnings if w]