from pathlib import Path
import csv,json
R=Path(__file__).resolve().parents[1]
fields={}
def add(unit,**kw):
 for k,v in kw.items():fields[k]=dict(unit=unit,meaning=v)
add('label',case='shape4 PCHIP k=4 or alt23 direct k=23, fixed gain offset',model='reference, half_slope or back',pair='target edge',leader='largest absolute exponential term',members='retained targets',best='smallest worst error at this size, tie by mask, none if absent',omitted='target dropped')
add('clock',u='D increment at original target zero',v='complement increment at original target zero')
add('clock squared',product='u times v',positive='sum of positive weighted products',negative='absolute sum of negative weighted products')
add('count',size='retained terms',event='crossing index from 1',count='simple interior zeros',passes='number of passing models',tested='subsets tested',stable='subsets passing all checks',with_DE='stable sets containing DE',nested_size='minimum reached by single deletions, −1 if untested',flags='number of flagged checks')
add('dimensionless',q='twice log of median absolute slope over absolute slope',p='diagnostic exponent',start='interval left endpoint',end='interval right endpoint',sign='leader product sign',log_ratio='log positive minus log negative',mean_pos='positive weighted mean q',mean_neg='negative weighted mean q',velocity='log ratio derivative',curvature='log ratio second derivative',balance='signed sum over absolute sum',moment1='signed first raw q moment normalized by absolute sum',moment2='signed second raw q moment normalized by absolute sum',cosine='weighted cosine',mask='integer subset code, bit 0 AB through bit 14 EF alphabetically',initial='sign at p=0',near='1 for numerically ambiguous boundary or stationary value',matches='1 for accepted oriented double crossing',p1='first interior root or −1',p_last='last interior root or −1',error='maximum absolute error in p, −1 if rejected',worst='maximum error over the three models, −1 if no stable match',nested='stable set reachable by deletions (binary) or count in frontier, −1 if untested',has_DE='1 for DE retained',mass0='fraction of full absolute product sum at p=0',tolerance='maximum permitted error, 1 for sign only',minimum_known='1 when all smaller sizes tested')
tables={}
for n,k in dict(terms='model pair',events='model event',leaders='model start',paths='model p',supports='model mask',stable='mask',criteria='tolerance',frontier='size',omissions='omitted').items():
 f=n+'.csv'
 with (R/'preflight/run'/f).open() as h:cols=next(csv.reader(h))
 tables[f]=dict(primary_key=['case']+k.split(),columns={c:fields[c] for c in cols},source='v109 targets.csv and summary.csv',generator='scripts/inspect_population_geometry_v110.py',filter={'stable':'all three checks passed','omissions':'14 terms, roots from reference','criteria':'best across tested sizes','frontier':'tested sizes only','supports':'all tested masks'}.get(n,'full set of 15'),sign='positive product reinforces, negative opposes',missing='no blank values, explicit sentinels in column descriptions')
(R/'csv_dictionary.json').write_text(json.dumps(tables,ensure_ascii=False,indent=2))
