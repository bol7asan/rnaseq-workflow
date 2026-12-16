import glob
import os
from datetime import date

#Category20, inlined so the script does not need bokeh.
colors = ['#1f77b4','#aec7e8','#ff7f0e','#ffbb78','#2ca02c','#98df8a',
          '#d62728','#ff9896','#9467bd','#c5b0d5','#8c564b','#c49c94',
          '#e377c2','#f7b6d2','#7f7f7f','#c7c7c7','#bcbd22','#dbdb8d',
          '#17becf','#9edae5']



today = date.today()

def hex_to_rgb(hexcode, alpha=0.1):
    hexcode = hexcode.lstrip('#')
    rgbcode = ','.join([str(int(hexcode[i:i+2], 16)) for i in (0, 2, 4)])
    return str(rgbcode)


bwfiles=[os.path.basename(x) for x in glob.glob(snakemake.params.bwDir+'/*.bw')]

#Create trackDb folder
fp=open(snakemake.output[0],'w')
for _nn, bwfile in enumerate(bwfiles):
    fp.write('track '+bwfile.split('.bw')[0]+'\n')
    fp.write('bigDataUrl '+bwfile+'\n')
    fp.write('shortLabel '+bwfile+'\n')
    fp.write('longLabel '+bwfile+'\n')
    fp.write('autoScale on \n')
    fp.write('type bigWig \n')
    fp.write('visibility full \n')
    fp.write('shortLabel '+bwfile+'\n')
    fp.write('color '+hex_to_rgb(colors[_nn % len(colors)])+'\n\n')
fp.close()


#Create hub file 
fp=open(snakemake.output[1],'w')
fp.write('hub RNA-Seq_' + str(today) +'\n')
fp.write('shortLabel RNA-Seq hub\n')
fp.write('longLabel RNA-Seq hub\n')
fp.write('genomesFile genomes.txt\n')
fp.write('email ' + snakemake.params.email + '\n')
fp.write('descriptionUrl none')
fp.close()

#Create genomes file
fp=open(snakemake.output[2],'w')
fp.write('genome ' + snakemake.params.build + '\n')
fp.write('trackDb ' + snakemake.params.build + '/trackDb.txt')
fp.close()
