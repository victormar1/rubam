from . import utils

addreplacerg = utils.PysamDispatcher('samtools', 'addreplacerg')
ampliconclip = utils.PysamDispatcher('samtools', 'ampliconclip')
ampliconstats = utils.PysamDispatcher('samtools', 'ampliconstats')
bam2fq = utils.PysamDispatcher('samtools', 'bam2fq')
bamshuf = utils.PysamDispatcher('samtools', 'bamshuf')
bedcov = utils.PysamDispatcher('samtools', 'bedcov')
calmd = utils.PysamDispatcher('samtools', 'calmd')
cat = utils.PysamDispatcher('samtools', 'cat')
checksum = utils.PysamDispatcher('samtools', 'checksum')
collate = utils.PysamDispatcher('samtools', 'collate')
consensus = utils.PysamDispatcher('samtools', 'consensus')
coverage = utils.PysamDispatcher('samtools', 'coverage')
cram_size = utils.PysamDispatcher('samtools', 'cram-size')
depad = utils.PysamDispatcher('samtools', 'depad')
depth = utils.PysamDispatcher('samtools', 'depth')
dict = utils.PysamDispatcher('samtools', 'dict')
faidx = utils.PysamDispatcher('samtools', 'faidx')
fasta = utils.PysamDispatcher('samtools', 'fasta')
fastq = utils.PysamDispatcher('samtools', 'fastq')
fixmate = utils.PysamDispatcher('samtools', 'fixmate')
flags = utils.PysamDispatcher('samtools', 'flags')
flagstat = utils.PysamDispatcher('samtools', 'flagstat')
fqidx = utils.PysamDispatcher('samtools', 'fqidx')
fqimport = utils.PysamDispatcher('samtools', 'import')
head = utils.PysamDispatcher('samtools', 'head')
idxstats = utils.PysamDispatcher('samtools', 'idxstats')
index = utils.PysamDispatcher('samtools', 'index')
markdup = utils.PysamDispatcher('samtools', 'markdup')
merge = utils.PysamDispatcher('samtools', 'merge')
mpileup = utils.PysamDispatcher('samtools', 'mpileup')
pad2unpad = utils.PysamDispatcher('samtools', 'pad2unpad')
phase = utils.PysamDispatcher('samtools', 'phase')
quickcheck = utils.PysamDispatcher('samtools', 'quickcheck')
reference = utils.PysamDispatcher('samtools', 'reference')
reheader = utils.PysamDispatcher('samtools', 'reheader')
reset = utils.PysamDispatcher('samtools', 'reset')
rmdup = utils.PysamDispatcher('samtools', 'rmdup')
samples = utils.PysamDispatcher('samtools', 'samples')
sort = utils.PysamDispatcher('samtools', 'sort')
split = utils.PysamDispatcher('samtools', 'split')
stats = utils.PysamDispatcher('samtools', 'stats')
targetcut = utils.PysamDispatcher('samtools', 'targetcut')
tview = utils.PysamDispatcher('samtools', 'tview')
version = utils.PysamDispatcher('samtools', 'version')
view = utils.PysamDispatcher('samtools', 'view')

__all__ = [
    'addreplacerg', 'ampliconclip', 'ampliconstats',
    'bam2fq', 'bamshuf', 'bedcov', 'calmd', 'cat', 'checksum',
    'collate', 'consensus', 'coverage', 'cram_size',
    'depad', 'depth', 'dict', 'faidx', 'fasta',
    'fastq', 'fixmate', 'flags', 'flagstat', 'fqidx',
    'fqimport', 'head', 'idxstats', 'index',
    'markdup', 'merge', 'mpileup', 'pad2unpad',
    'phase', 'quickcheck', 'reference', 'reheader',
    'reset', 'rmdup', 'samples', 'sort', 'split',
    'stats', 'targetcut', 'tview', 'version', 'view',
]
