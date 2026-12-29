from pathlib import Path
A=Path('w8_31.txt').read_text().splitlines()
Path('w9_33.txt').write_text(''.join(r+'00\n' for r in A)+'0'*31+'11\n'+'0'*31+'10\n')
# Auxiliary cyclic checks. The size 24 pattern is independently specified.
for n,t,seed in [(17,6,[0,1,3,13]),(24,7,[0,23,21,4,13]),(26,8,[0,1,5,15,24])]:
    Path(f'prior{t}.txt').write_text(''.join(''.join(str(int((j-i)%n in seed)) for j in range(n))+'\n' for i in range(n)))
