for first in range(1,len(r.pages)+1,8):
    im=Image.new('RGB',(4*274,2*388),'#ddd')
    for j in range(min(8,len(r.pages)-first+1)):
        im.paste(Image.open(f'work/mslect-{first+j:02}.png').resize((271,385)),(274*(j%4),388*(j//4)))
    im.save(f'work/lecture-sheet-{first}.png')
