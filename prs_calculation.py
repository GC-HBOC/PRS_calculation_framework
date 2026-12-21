import sys
import argparse
import os
import math
import json

# implementation based exclusively on Python standard library

parser = argparse.ArgumentParser(epilog="See https://github.com/GC-HBOC/PRS_calculation_framework/ for further documentation.")
parser.add_argument("-o", "--output", help="Specification of CanRisk-compatible output VCF file. Default: Input VCF file name with suffix *.canrisk.vcf")
parser.add_argument('-n', '--novcf', action='store_true', help='If set, generation of output VCF is omitted (and -o is ignored).')
parser.add_argument("-j", "--json_output", metavar="PATH", help="Write structured calculation results to a JSON file.")
parser.add_argument("-a", "--anc", type=str, choices=['AFR', 'EAS', 'EUR', 'SAS'], help="Specification of presumed ancestry (AFR, EAS, EUR, or SAS). If set, ancestry check is omitted.")
parser.add_argument("-ap", "--anc_prefix", action = 'store_true', help="If set, a prefix specifying predicted or pre-defined ancestry will be added to the output file name.")
parser.add_argument("-dec", "--dec_places", type=int, choices=range(1,9), default=3, help="Maximum number of decimal places in terminal output (default: 3).")
parser.add_argument("-d", "--min_depth", type=int, default=10, help="Minimum read depth required for genotyping (default: 10).")
parser.add_argument("prs_template_file", help="PRS template file in TSV format.")
parser.add_argument("VCF_file", help="Sample VCF file, generated via BCFtools. File ending has to be *.vcf")
args = parser.parse_args()

TEMPLATE = args.prs_template_file
INPUT_VCF = args.VCF_file
if INPUT_VCF[-4:] != ".vcf": sys.exit("VCF input file name must end with .vcf\n")
OFNAME = INPUT_VCF[:-4] + '.canrisk.vcf' if args.output == None else args.output
NOVCF = args.novcf
MINDP = args.min_depth
ANC = args.anc
VERSION = '1.0'

VALID_GT = ['0/0', '0/1', '1/0', '1/1']

CONVERT_DICT = dict()
AFS = dict()
REVERSE_DICT = dict()
PC1, PC2, PC3 = [], [], []
REF_VARS = []
WEIGHTS = []
AFR_MEAN, AFR_SD = None, None
EAS_MEAN, EAS_SD = None, None
EUR_MEAN, EUR_SD = None, None
SAS_MEAN, SAS_SD = None, None

### PARSE TEMPLATE FILE

with open(TEMPLATE) as infile:
    for line in infile:
        if line.startswith('#CHROM'):
            #CHROM	POS	REF	ALT	EFF	AF_AFR	AF_EAS	AF_EUR	AF_SAS	AF_MEAN	PC1	PC2	PC3	VCF_CHROM	VCF_POS	VCF_REF	VCF_ALT	REVERSE
            # get column indices, first 4 columns have to be PRS locus, remaining columns can be swapped
            ll = line.rstrip().split('\t')
            try:
                EFF_IND = ll.index('EFF')
                AF_AFR_IND, AF_EAS_IND, AF_EUR_IND, AF_SAS_IND, AF_MEAN_IND =  ll.index('AF_AFR'), ll.index('AF_EAS'), ll.index('AF_EUR'), ll.index('AF_SAS'), ll.index('AF_MEAN')
                PC1_IND, PC2_IND, PC3_IND = ll.index('PC1'), ll.index('PC2'), ll.index('PC3')
                VCF_CHROM_IND, VCF_POS_IND, VCF_REF_IND, VCF_ALT_IND, REVERSE_IND = ll.index('VCF_CHROM'), ll.index('VCF_POS'), ll.index('VCF_REF'), ll.index('VCF_ALT'), ll.index('REVERSE')
            except:
                sys.exit('Can not parse template file, is it in valid format??\n')
        
        elif line.startswith('#'):
            # parse means and standard deviations (sds)
            if line.startswith('#AFR_MEAN='):
                try:
                    AFR_MEAN = float(line.rstrip().split('=')[1])
                except:
                    sys.stderr.write('Unable to parse AFR_MEAN.\n')
            elif line.startswith('#AFR_SD='):
                try:
                    AFR_SD = float(line.rstrip().split('=')[1])
                except:
                    sys.stderr.write('Unable to parse AFR_SD.\n')
            if line.startswith('#EAS_MEAN='):
                try:
                    EAS_MEAN = float(line.rstrip().split('=')[1])
                except:
                    sys.stderr.write('Unable to parse EAS_MEAN.\n')
            elif line.startswith('#EAS_SD='):
                try:
                    EAS_SD = float(line.rstrip().split('=')[1])
                except:
                    sys.stderr.write('Unable to parse EAS_SD.\n')
            elif line.startswith('#EUR_MEAN='):
                try:
                    EUR_MEAN = float(line.rstrip().split('=')[1])
                except:
                    sys.stderr.write('Unable to parse EUR_MEAN.\n')
            elif line.startswith('#EUR_SD='):
                try:
                    EUR_SD = float(line.rstrip().split('=')[1])
                except:
                    sys.stderr.write('Unable to parse EUR_SD.\n')
            elif line.startswith('#SAS_MEAN='):
                try:
                    SAS_MEAN = float(line.rstrip().split('=')[1])
                except:
                    sys.stderr.write('Unable to parse SAS_MEAN.\n')
            elif line.startswith('#SAS_SD='):
                try:
                    SAS_SD = float(line.rstrip().split('=')[1])
                except:
                    sys.stderr.write('Unable to parse SAS_SD.\n')
            
        else:
            ll = line.rstrip().split()
            REF_VAR = (ll[0], ll[1], ll[2], ll[3]) # original PRS variant
            CONVERT_DICT[(ll[VCF_CHROM_IND], ll[VCF_POS_IND])] = (REF_VAR, (ll[VCF_REF_IND], ll[VCF_ALT_IND]), []) # (REF_VAR, expected VAR, observed VARs including DP and GT)
                  
            REF_VARS.append(REF_VAR)
            REVERSE_DICT[REF_VAR] = True if ll[REVERSE_IND] == "1" else False
            AFS[REF_VAR] = (float(ll[AF_AFR_IND]),  float(ll[AF_EAS_IND]), float(ll[AF_EUR_IND]), float(ll[AF_SAS_IND]), float(ll[AF_MEAN_IND]) ) # AF_AFR	AF_EAS	AF_EUR	AF_SAS	AF_MEAN
            # TODO catch typecast errors
            PC1.append(float(ll[PC1_IND]))
            PC2.append(float(ll[PC2_IND]))
            PC3.append(float(ll[PC3_IND]))
            WEIGHTS.append(float(ll[EFF_IND]))


## PARSE VCF
with open(INPUT_VCF) as infile:
    for line in infile:
        if not line.startswith('#'):
            ll = line.rstrip().split('\t')
            VAR_POS = (ll[0], ll[1])
            gt = ll[9].split(':')[0]
            if VAR_POS in CONVERT_DICT:                
                try:
                    dp = int([_ for _ in ll[7].split(';') if _.startswith('DP=')][0].split('=')[1])
                except:
                    dp = 0
                CONVERT_DICT[VAR_POS][2].append((ll[3], ll[4], dp, gt)) # (REF, ALT, DP, GT)
        elif line.startswith('#CHROM'):
            ll = line.rstrip().split('\t')
            SAMPLE = ll[9]

sys.stdout.write('### Sample ' + SAMPLE + '\n' )

FOUND = [0] * len(REF_VARS)
GT = [0] * len(REF_VARS)
DP = [0] * len(REF_VARS) ### extra DP list in case input VCFs contains already dosages


for key in CONVERT_DICT:
    
    vind = REF_VARS.index(CONVERT_DICT[key][0])
    # ('chr4', '91675081') (('4', '92596232', 'G', 'A'), ('G', 'A'), [('G', 'A', 42, '1/1')]) #HG00146
   
    valid_calls = [_ for _ in CONVERT_DICT[key][2] if _[3] in VALID_GT]
    found_var = [_ for _ in CONVERT_DICT[key][2] if (_[0], _[1]) == (CONVERT_DICT[key][1][0], CONVERT_DICT[key][1][1])]

    if not REVERSE_DICT[CONVERT_DICT[key][0]]:
        # counts expected variant only
        if found_var and found_var[0][3] in VALID_GT:
            FOUND[vind] = 1
            DP[vind] = found_var[0][2]
            GT[vind] = found_var[0][3]
        elif valid_calls:
            FOUND[vind] = 1
            DP[vind] = valid_calls[0][2]
            GT[vind] = '0/0'
    else:

        if valid_calls and not any(_[1] != '.' and _[3] not in VALID_GT for _ in CONVERT_DICT[key][2]):
        #if len(CONVERT_DICT[key][2]) and len(CONVERT_DICT[key][2]) == len(valid_calls):
            ## .. all calls are needed to be valid to count REF alleles
            FOUND[vind] = 1
            DP[vind] = valid_calls[0][2]
            _gt = 0
            # count occurences of alternative alleles, as number of observed REF alleles are to be counted
            for _var in  valid_calls:
                if _var[1] != '.':
                    if _var[3] in ['0/1', '1/0']:
                        _gt += 1
                    elif _var[3] == '1/1':
                        _gt +=2
            if _gt == 2:
                GT[vind] = '1/1'
            elif _gt == 1:
                GT[vind] = '0/1'
            elif _gt == 0:
                GT[vind] = '0/0'
            else:
               sys.stderr.write('Unable to parse no. of alternative genotypes of reverse PRS variant ' + key[0] + ':' + key[1] + '\n')
               FOUND[vind] = 0
               DP[vind] = 0

sys.stdout.write('=> Found ' + str(sum(FOUND)) + ' of ' + str(len(FOUND)) +' PRS variants\n')
nvalid = 0
if sum(FOUND) < len(FOUND): sys.stdout.write('Could not find:\n' )
for i in range(len(FOUND)):
    if FOUND[i] == 0:
        REF_VAR = REF_VARS[i]
        sys.stdout.write('\t'.join([REF_VAR[0], REF_VAR[1], REF_VAR[2], REF_VAR[3]]) + '\n')
    else:
        if DP[i] >= MINDP:
            nvalid += 1
if nvalid == 1:
    sys.stdout.write('=> Genotype of ' + str(nvalid) + ' variant will be included in PRS calculation\n')
else:
    sys.stdout.write('=> Genotypes of ' + str(nvalid) + ' variants will be included in PRS calculation\n')

ancestry_check = None
ANCS = ["AFR", "EAS", "EUR", "SAS"]
if ANC == None:
    #### ANC CHECK
    ANC_GT = []
    c = 0
    for i in range(len(FOUND)):
        if FOUND[i] and DP[i] >= MINDP:
            if not REVERSE_DICT[REF_VARS[i]]:
                if GT[i] == '0/0':
                    ANC_GT.append(0)
                elif GT[i] in ['0/1', '1/0']:
                    ANC_GT.append(0.5)
                else:
                     ANC_GT.append(1)
            else:
                if GT[i] == '0/0':
                    ANC_GT.append(1)
                elif GT[i] in ['0/1', '1/0']:
                    ANC_GT.append(0.5)
                else:
                     ANC_GT.append(0)
        else:
            c +=1
            ANC_GT.append(float(AFS[REF_VARS[i]][-1]))
            
    sys.stdout.write('### ANCESTRY CHECK\n' )
    #sys.stderr.write('Using genotypes from ' + str(len(REF_VARS)-c) + ' out of ' + str(len(REF_VARS)) + ' variants\n' )

    # AFR
    af = [AFS[_][0] for _ in REF_VARS]
    X, Y, Z = 0, 0, 0
    for pc1, pc2, pc3, gt in zip(PC1, PC2, PC3, af): X, Y, Z = X + pc1*gt, Y + pc2*gt, Z + pc3*gt
    AFR_X, AFR_Y, AFR_Z = X, Y, Z
    sys.stdout.write('AFR data point is ' + str(round(X, args.dec_places)) + ' ' + str(round(Y, args.dec_places)) + ' ' + str(round(Z, args.dec_places)) + '\n' )
    # EAS
    af = [AFS[_][1] for _ in REF_VARS]
    X, Y, Z = 0, 0, 0
    for pc1, pc2, pc3, gt in zip(PC1, PC2, PC3, af): X, Y, Z = X + pc1*gt, Y + pc2*gt, Z + pc3*gt
    EAS_X, EAS_Y, EAS_Z = X, Y, Z
    sys.stdout.write('EAS data point is ' + str(round(X, args.dec_places)) + ' ' + str(round(Y, args.dec_places)) + ' ' + str(round(Z, args.dec_places)) + '\n' )
    # EUR
    af = [AFS[_][2] for _ in REF_VARS]
    X, Y, Z = 0, 0, 0
    for pc1, pc2, pc3, gt in zip(PC1, PC2, PC3, af): X, Y, Z = X + pc1*gt, Y + pc2*gt, Z + pc3*gt
    EUR_X, EUR_Y, EUR_Z = X, Y, Z
    sys.stdout.write('EUR data point is ' + str(round(X, args.dec_places)) + ' ' + str(round(Y, args.dec_places)) + ' ' + str(round(Z, args.dec_places)) + '\n' )
    # SAS
    af = [AFS[_][3] for _ in REF_VARS]
    X, Y, Z = 0, 0, 0
    for pc1, pc2, pc3, gt in zip(PC1, PC2, PC3, af): X, Y, Z = X + pc1*gt, Y + pc2*gt, Z + pc3*gt
    SAS_X, SAS_Y, SAS_Z = X, Y, Z
    sys.stdout.write('SAS data point is ' + str(round(X, args.dec_places)) + ' ' + str(round(Y, args.dec_places)) + ' ' + str(round(Z, args.dec_places)) + '\n' )


    X = 0
    for pc, gt in zip(PC1, ANC_GT): X += pc*gt
    Y = 0
    for pc, gt in zip(PC2, ANC_GT): Y += pc*gt
    Z = 0
    for pc, gt in zip(PC3, ANC_GT): Z += pc*gt
    edafr = ( (X-AFR_X)**2 + (Y - AFR_Y)**2 + (Z - AFR_Z)**2 )**(1/2) 
    edeas = ( (X-EAS_X)**2 + (Y - EAS_Y)**2 + (Z - EAS_Z)**2 )**(1/2)
    edeur = ( (X-EUR_X)**2 + (Y - EUR_Y)**2 + (Z- EUR_Z)**2 )**(1/2)
    edsas = ( (X-SAS_X)**2 + (Y - SAS_Y)**2 + (Z - SAS_Z)**2 )**(1/2)
    denominator = 1/edafr**2 + 1/edeas**2 + 1/edeur**2 + 1/edsas**2

    sys.stdout.write('Sample data point is ' + str(round(X, args.dec_places)) + ' ' + str(round(Y, args.dec_places)) + ' ' + str(round(Z, args.dec_places)) + '\n' )
    
    sys.stdout.write('Euclidean distance to AFR data point is ' + str(round(edafr, args.dec_places)) + ' (' +  str(round(100 * (1/edafr**2)/denominator, 2)) + '%)\n' )    
    sys.stdout.write('Euclidean distance to EAS data point is ' + str(round(edeas, args.dec_places)) + ' (' +  str(round(100 *  (1/edeas**2)/denominator, 2)) + '%)\n' )
    sys.stdout.write('Euclidean distance to EUR data point is ' + str(round(edeur, args.dec_places)) + ' (' +  str(round(100 *  (1/edeur**2)/denominator, 2)) + '%)\n' )
    sys.stdout.write('Euclidean distance to SAS data point is ' + str(round(edsas, args.dec_places)) + ' (' +  str(round(100 *  (1/edsas**2)/denominator, 2)) + '%)\n' )
    #print(edafr, edeas, edeur, edsas)

    minind = [edafr, edeas, edeur, edsas].index(min([edafr, edeas, edeur, edsas]))
    ANC = ANCS[minind]
    if args.json_output is not None:
        distances = dict(zip(ANCS, [edafr, edeas, edeur, edsas]))
        ancestry_check = {
            "sample_coordinates": [X, Y, Z],
            "reference_coordinates": {
                "AFR": [AFR_X, AFR_Y, AFR_Z],
                "EAS": [EAS_X, EAS_Y, EAS_Z],
                "EUR": [EUR_X, EUR_Y, EUR_Z],
                "SAS": [SAS_X, SAS_Y, SAS_Z],
            },
            "euclidean_distances": distances,
            "inverse_squared_distance_percentages": {
                ancestry: 100 * (1 / distance**2) / denominator
                for ancestry, distance in distances.items()
            },
        }
sys.stdout.write('=> Sample is ' + ANC + '\n' )

# OFNAME was specified initially 
if args.anc_prefix: OFNAME = os.path.join(os.path.dirname(OFNAME), ANC + '_' + os.path.basename(OFNAME))

if args.json_output is not None:
    protected_paths = [TEMPLATE, INPUT_VCF]
    if not NOVCF:
        protected_paths.append(OFNAME)
    for path in protected_paths:
        if (os.path.realpath(args.json_output) == os.path.realpath(path)
                or (os.path.exists(args.json_output) and os.path.exists(path)
                    and os.path.samefile(args.json_output, path))):
            parser.error("--json_output must differ from the input and output VCF and template paths")

imputed_dosages = {}
PRS_SUM = 0
PRS_SUM_MIN, PRS_SUM_MAX = 0, 0
 

if not NOVCF:
    sys.stdout.write('### WRITING OUTPUT VCF\n' )
    with open(OFNAME, 'w') as outfile:
        outfile.write("##fileformat=VCFv4.2\n")
        outfile.write("##source=GC-HBOC-CanRisk-Pipeline_v" + VERSION + "\n")
        outfile.write('##INFO=<ID=DP,Number=1,Type=Integer,Description="Total read depth at the locus">\n')
        outfile.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        outfile.write('##FORMAT=<ID=DS,Number=1,Type=Float,Description="Imputed Alternate Allele Dosage">\n')
        outfile.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" +  SAMPLE + "\n")
        
        for i in range(len(REF_VARS)):
            outfile.write(REF_VARS[i][0] + '\t')
            outfile.write(REF_VARS[i][1] + '\t.\t')
            outfile.write(REF_VARS[i][2] + '\t') # REF
            outfile.write(REF_VARS[i][3] + '\t.\t') # ALT & QUAL
            
            if FOUND[i]:
                tags = []
                if DP[i] < MINDP:
                    tags.append('DP<' + str(MINDP))
                if not len(tags):
                    tags.append("PASS")
                outfile.write(';'.join(tags) + '\t') # FILTER & INFO
                if DP[i] < MINDP:
                    anc_ind = ANCS.index(ANC)
                    outfile.write('.\tGT:DS\t./.:' + str(AFS[REF_VARS[i]][anc_ind] * 2) )
                    dosage = AFS[REF_VARS[i]][anc_ind] * 2
                    PRS_SUM += dosage * WEIGHTS[i]
                    if args.json_output is not None:
                        imputed_dosages[i] = dosage
                    if WEIGHTS[i] >= 0:
                        PRS_SUM_MAX += 2 * WEIGHTS[i]
                    else:
                        PRS_SUM_MIN += 2 * WEIGHTS[i]
                else:
                    outfile.write('DP=' + str(DP[i]) + '\t')
                    if not REVERSE_DICT[REF_VARS[i]]:
                        outfile.write('GT\t' + GT[i])
                        if GT[i] in ['0/1', '1/0']: 
                            PRS_SUM += WEIGHTS[i]
                            PRS_SUM_MIN += WEIGHTS[i]
                            PRS_SUM_MAX += WEIGHTS[i]
                        elif GT[i] == '1/1': 
                            PRS_SUM += (2 * WEIGHTS[i])
                            PRS_SUM_MIN += (2 * WEIGHTS[i])
                            PRS_SUM_MAX += (2 * WEIGHTS[i])

                    else:
                        if GT[i] == '0/0':
                            outfile.write('GT\t1/1')
                            PRS_SUM += 2 * WEIGHTS[i]
                            PRS_SUM_MIN += (2 * WEIGHTS[i])
                            PRS_SUM_MAX += (2 * WEIGHTS[i])
                        elif GT[i] in ['0/1', '1/0']:
                            outfile.write('GT\t0/1')
                            PRS_SUM += WEIGHTS[i]
                            PRS_SUM_MIN += WEIGHTS[i]
                            PRS_SUM_MAX += WEIGHTS[i]
                        else:
                            outfile.write('GT\t0/0')          
                        
            else:
                outfile.write("NotGenotyped\t.\t") # FILTER & INFO
                anc_ind = ANCS.index(ANC)
                outfile.write('GT:DS\t./.:' + str(AFS[REF_VARS[i]][anc_ind] * 2) )
                dosage = AFS[REF_VARS[i]][anc_ind] * 2
                PRS_SUM += dosage * WEIGHTS[i]
                if args.json_output is not None:
                    imputed_dosages[i] = dosage
                if WEIGHTS[i] >= 0:
                    PRS_SUM_MAX += 2 * WEIGHTS[i]
                else:
                    PRS_SUM_MIN += 2 * WEIGHTS[i]
            outfile.write('\n')
    sys.stdout.write('=> OUTPUT VCF written to ' + OFNAME + '\n' )

else:
    for i in range(len(REF_VARS)):        
        if FOUND[i]:
            if DP[i] < MINDP:
                anc_ind = ANCS.index(ANC)
                dosage = AFS[REF_VARS[i]][anc_ind] * 2
                PRS_SUM += dosage * WEIGHTS[i]
                if args.json_output is not None:
                    imputed_dosages[i] = dosage
                if WEIGHTS[i] >= 0:
                    PRS_SUM_MAX += 2 * WEIGHTS[i]
                else:
                    PRS_SUM_MIN += 2 * WEIGHTS[i]
            else:
                if not REVERSE_DICT[REF_VARS[i]]:
                    if GT[i] in ['0/1', '1/0']: 
                        PRS_SUM += WEIGHTS[i]
                        PRS_SUM_MIN += WEIGHTS[i]
                        PRS_SUM_MAX += WEIGHTS[i]
                    elif GT[i] == '1/1': 
                        PRS_SUM += (2 * WEIGHTS[i])
                        PRS_SUM_MIN += (2 * WEIGHTS[i])
                        PRS_SUM_MAX += (2 * WEIGHTS[i])
                else:
                    if GT[i] == '0/0':
                        PRS_SUM += 2 * WEIGHTS[i]
                        PRS_SUM_MIN += (2 * WEIGHTS[i])
                        PRS_SUM_MAX += (2 * WEIGHTS[i])
                    elif GT[i] in ['0/1', '1/0']:
                        PRS_SUM += WEIGHTS[i]
                        PRS_SUM_MIN += WEIGHTS[i]
                        PRS_SUM_MAX += WEIGHTS[i]               
        else:
            anc_ind = ANCS.index(ANC)
            dosage = AFS[REF_VARS[i]][anc_ind] * 2
            PRS_SUM += dosage * WEIGHTS[i]
            if args.json_output is not None:
                imputed_dosages[i] = dosage
            if WEIGHTS[i] >= 0:
                PRS_SUM_MAX += 2 * WEIGHTS[i]
            else:
                PRS_SUM_MIN += 2 * WEIGHTS[i]

sys.stdout.write('### PRS\n' )
sys.stdout.write('=> Raw PRS is ' + str(round(PRS_SUM, args.dec_places)) + ' (min=' + str(round(PRS_SUM_MIN, args.dec_places)) + ', max=' + str(round(PRS_SUM_MAX, args.dec_places))  + ')' +  '\n')
ZSCORE = None 
if ANC == "AFR":
    if AFR_MEAN == None and AFR_SD == None:
        sys.stderr.write("Mean and standard deviation for AFR PRS unkonwn\n")
    elif AFR_MEAN == None:
        sys.stderr.write("Mean for AFR PRS unkonwn\n")
    elif AFR_SD == None:
        sys.stderr.write("Standard deviation for AFR PRS unkonwn\n")
    else:
        ZSCORE = (PRS_SUM - AFR_MEAN)/AFR_SD
        ZSCORE_MIN = (PRS_SUM_MIN - AFR_MEAN)/AFR_SD
        ZSCORE_MAX = (PRS_SUM_MAX - AFR_MEAN)/AFR_SD
elif ANC == "EAS":
    if EAS_MEAN == None and EAS_SD == None:
        sys.stderr.write("Mean and standard deviation for EAS PRS unkonwn\n")
    elif EAS_MEAN == None:
        sys.stderr.write("Mean for EAS PRS unkonwn\n")
    elif EAS_SD == None:
        sys.stderr.write("Standard deviation for EAS PRS unkonwn\n")
    else:
        ZSCORE = (PRS_SUM - EAS_MEAN)/EAS_SD
        ZSCORE_MIN = (PRS_SUM_MIN - EAS_MEAN)/EAS_SD
        ZSCORE_MAX = (PRS_SUM_MAX - EAS_MEAN)/EAS_SD
elif ANC == "EUR":
    if EUR_MEAN == None and EUR_SD == None:
        sys.stderr.write("Mean and standard deviation for EUR PRS unkonwn\n")
    elif EUR_MEAN == None:
        sys.stderr.write("Mean for EUR PRS unkonwn\n")
    elif EUR_SD == None:
        sys.stderr.write("Standard deviation for EUR PRS unkonwn\n")
    else:
        ZSCORE = (PRS_SUM - EUR_MEAN)/EUR_SD
        ZSCORE_MIN = (PRS_SUM_MIN - EUR_MEAN)/EUR_SD
        ZSCORE_MAX = (PRS_SUM_MAX - EUR_MEAN)/EUR_SD
elif ANC == "SAS":
    if SAS_MEAN == None and SAS_SD == None:
        sys.stderr.write("Mean and standard deviation for SAS PRS unkonwn\n")
    elif SAS_MEAN == None:
        sys.stderr.write("Mean for SAS PRS unkonwn\n")
    elif SAS_SD == None:
        sys.stderr.write("Standard deviation for SAS PRS unkonwn\n")
    else:
        ZSCORE = (PRS_SUM - SAS_MEAN)/SAS_SD
        ZSCORE_MIN = (PRS_SUM_MIN - SAS_MEAN)/SAS_SD
        ZSCORE_MAX = (PRS_SUM_MAX - SAS_MEAN)/SAS_SD
if ZSCORE or ZSCORE == 0: 
    sys.stdout.write("=> Normalized z-score is " + str(round(ZSCORE, args.dec_places)) + " (min=" + str(round(ZSCORE_MIN, args.dec_places))  + ', max=' + str(round(ZSCORE_MAX, args.dec_places))   + ")\n")
    PERC = 0.5 * (1 + math.erf(ZSCORE / math.sqrt(2))) * 100
    PERC_MIN = 0.5 * (1 + math.erf(ZSCORE_MIN / math.sqrt(2))) * 100
    PERC_MAX = 0.5 * (1 + math.erf(ZSCORE_MAX / math.sqrt(2))) * 100
    sys.stdout.write("=> Left-tailed percentile is " + str(round(PERC, args.dec_places)) + ' (min=' + str(round(PERC_MIN, args.dec_places))  + ', max=' + str(round(PERC_MAX, args.dec_places)) +")\n")
    

if args.json_output is not None:
    imputed_variants = []
    for i, dosage in imputed_dosages.items():
        chrom, pos, ref, alt = REF_VARS[i]
        imputed_variants.append({
            "chromosome": chrom,
            "position": int(pos),
            "ref": ref,
            "alt": alt,
            "reason": "low_depth" if FOUND[i] else "not_genotyped",
            "dosage": dosage,
        })

    results = {
        "sample": {
            "id": SAMPLE,
            "total_variants": len(FOUND),
            "identified_variants": sum(FOUND),
            "usable_genotypes": nvalid,
        },
        "ancestry": {"assigned": ANC, "check": ancestry_check},
        "output_vcf": None if NOVCF else OFNAME,
        "prs": {
            "raw": {"value": PRS_SUM, "min": PRS_SUM_MIN, "max": PRS_SUM_MAX},
            "z_score": None if ZSCORE is None else {
                "value": ZSCORE, "min": ZSCORE_MIN, "max": ZSCORE_MAX,
            },
            "percentile": None if ZSCORE is None else {
                "value": PERC, "min": PERC_MIN, "max": PERC_MAX,
            },
        },
        "imputation": {"count": len(imputed_variants), "variants": imputed_variants},
    }
    try:
        json_text = json.dumps(results, indent=2, allow_nan=False)
        with open(args.json_output, "w", encoding="utf-8") as json_file:
            json_file.write(json_text + "\n")
    except (OSError, ValueError) as error:
        sys.exit(f"Could not write JSON output to {args.json_output}: {error}")
