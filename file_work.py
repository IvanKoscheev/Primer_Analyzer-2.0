import re
from Bio import SeqIO
from Bio.Seq import Seq
from thermodynamics import Thermo
from recomendations import Seq_Recom
t = Thermo()
r = Seq_Recom()
class File_Work:
    def parse_probe_line(self,line_text):
        pattern = r"^(?:([A-Za-z0-9]+)[-/_])?([A-Za-z]+)(?:[-/_]([A-Za-z0-9]+))?$"
        match = re.match(pattern, line_text)
        if match: 
            probe_seq = Seq(match.group(2).upper())
            return probe_seq, line_text
        else:
            return None, None
    def open_file(self,file):
        try:
            records = list(SeqIO.parse(file, "fasta"))
            if records:
                sequences = [rec.seq for rec in records]
                descriptions = [rec.description for rec in records]
                return sequences, descriptions
        except Exception:
            with open(file, 'r', encoding='utf-8') as f:
                sequences = []
                descriptions = []
                for line_num, line in enumerate(f, 1):
                    cleaned_line = line.strip()
                    if not cleaned_line:
                        continue
                    seq, description = self.parse_probe_line(cleaned_line)
                    if seq == None:
                        return f'Incorrect symbols in line {line_num}.\'{cleaned_line}\'', True
                    else:
                        sequences.append(seq)
                        descriptions.append(description)
                return sequences, descriptions
    def create_table(self,seq,descr,mode):
        table = {
            'Sequence' : descr,
            'Tm' : round(t.melting_point(seq),2),
            'GC' : r.gc_content(seq),
            'Hairpins' : t.check_hairpins(seq),
            'Warnings' : r.check_warnings(seq, mode)
        }
        return table
