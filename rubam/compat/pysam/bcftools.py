from . import utils

annotate = utils.PysamDispatcher('bcftools', 'annotate')
call = utils.PysamDispatcher('bcftools', 'call')
cnv = utils.PysamDispatcher('bcftools', 'cnv')
concat = utils.PysamDispatcher('bcftools', 'concat')
consensus = utils.PysamDispatcher('bcftools', 'consensus')
convert = utils.PysamDispatcher('bcftools', 'convert')
csq = utils.PysamDispatcher('bcftools', 'csq')
filter = utils.PysamDispatcher('bcftools', 'filter')
gtcheck = utils.PysamDispatcher('bcftools', 'gtcheck')
head = utils.PysamDispatcher('bcftools', 'head')
index = utils.PysamDispatcher('bcftools', 'index')
isec = utils.PysamDispatcher('bcftools', 'isec')
merge = utils.PysamDispatcher('bcftools', 'merge')
mpileup = utils.PysamDispatcher('bcftools', 'mpileup')
norm = utils.PysamDispatcher('bcftools', 'norm')
plugin = utils.PysamDispatcher('bcftools', 'plugin')
query = utils.PysamDispatcher('bcftools', 'query')
reheader = utils.PysamDispatcher('bcftools', 'reheader')
roh = utils.PysamDispatcher('bcftools', 'roh')
sort = utils.PysamDispatcher('bcftools', 'sort')
stats = utils.PysamDispatcher('bcftools', 'stats')
view = utils.PysamDispatcher('bcftools', 'view')

__all__ = [
    'annotate', 'call', 'cnv', 'concat', 'consensus',
    'convert', 'csq', 'filter', 'gtcheck', 'head',
    'index', 'isec', 'merge', 'mpileup', 'norm',
    'plugin', 'query', 'reheader', 'roh', 'sort',
    'stats', 'view',
]
