from file_work import File_Work
from thermodynamics import Thermo
import sys
import pandas as pd
f = File_Work()
data = Thermo()
mode = int(input('Select a mode(1 - primers, 2 - probes): '))
if mode != 1 and mode != 2:
    print('Incorrect mode')
    sys.exit()
file_name = input('Input file path: ')
for i in ['dnac', 'c_na', 'c_k', 'c_mg', 'c_dntp', 'c_tris', 'c_dmso', 'c_fmd']:
    x = (input(f'Input {i}: '))
    if x:
        setattr(data, i, int(x))
sequences, descriptions = f.open_file(file_name)
if descriptions == True:
    print(sequences)
    sys.exit()
table = [f.create_table(sequence,description,mode) for sequence, description in zip(sequences, descriptions)]
df = pd.DataFrame(table)
def color(row):
    def has_content(val):
        if isinstance(val, (list, tuple, dict)):
            return len(val) > 0
        if isinstance(val, bool):
            return val
        if val is None or val == "":
            return False
        if pd.isna(val):
            return False
        return True
    if has_content(row['Hairpins']) or has_content(row['Warnings']):
        return ['background-color: #FCE4D6'] * len(row)
    return [''] * len(row)
styled_df = df.style.apply(color, axis=1)
styled_df.to_excel('my_table.xlsx', index=False)

        
            