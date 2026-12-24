"""The older class for VCF files, which reads their lines in Python.

:class:`~pysam.VariantFile` replaces it.

Lines are dictionaries with the keys chrom, pos (from 0), id, ref, alt (list),
qual, filter (list), info (dictionary), format (list), and one key per sample
that gives a dictionary. Values of info and samples are lists. A genotype is a
list of 1 or 3 elements: the alleles, and the separator between them.

A VCF can be restricted to *regions*, a list of (chrom, start, end), and check
alleles with a *reference*, an object with a method fetch(chrom, start, end).
"""

import copy
import re
from collections import namedtuple

from ..._rubam import _pysam
from .libctabix import Parser, Tabixfile
from .libcutils import force_str

__all__ = ["VCF", "VCFRecord"]

gtsRegEx = re.compile("[|/\\\\]")
alleleRegEx = re.compile("^[ACGTN]+$")

FORMAT = namedtuple("FORMAT", "id numbertype number type description missingvalue")


def get_sequence(chrom, start, end, fa):
    """Sequence of 0-based coordinates, with N where there is none."""
    if end <= start:
        return ""
    if not fa:
        return "N" * (end - start)
    if start < 0:
        return "N" * (-start) + get_sequence(chrom, 0, end, fa).upper()
    return fa.fetch(chrom, start, end).upper().ljust(end - start, "N")


def parse_regions(string):
    """Parse a region string into a list of (chrom, start, end)."""
    result = []
    for r in string.split(","):
        elts = r.split(":")
        chrom, start, end = elts[0], 0, 3000000000
        if len(elts) > 2:
            raise ValueError("Don't understand region string '%s'" % r)
        if len(elts) == 2 and elts[1]:
            try:
                start, end = map(int, elts[1].split("-"))
            except ValueError:
                raise ValueError("Don't understand region string '%s'" % r) from None
            start -= 1
        result.append((chrom, start, end))
    return result


class VCFRecord(_pysam.GenotypesProxy):
    """vcf record.

    initialized from data and vcf meta
    """

    def __new__(cls, vcf):
        self = super().__new__(cls, vcf.encoding)
        self.vcf = vcf
        return self

    def __copy__(self):
        record = type(self)(self.vcf)
        record._load(self._line)
        return record

    def _text(self, column):
        return force_str(self._field(column), self.vcf.encoding)

    def error(self, line, error, opt=None):
        """raise error."""
        # pass to vcf file for error handling
        return self.vcf.error(line, error, opt)

    @property
    def contig(self):
        return self._field(0)

    @property
    def pos(self):
        return self._pos

    @property
    def id(self):
        return self._field(2)

    @property
    def ref(self):
        return self._field(3)

    @property
    def alt(self):
        alt = self._text(4)
        return [] if alt == "." else alt.upper().split(",")

    @property
    def qual(self):
        qual = self._field(5)
        if qual == b".":
            return -1
        try:
            return float(qual)
        except ValueError:
            self.vcf.error(str(self), self.vcf.QUAL_NOT_NUMERICAL)

    @property
    def filter(self):
        f = self._text(6)
        # postpone checking that filters exist.  Encode missing filter or no filtering as empty list
        return [] if f in (".", "PASS", "0") else f.split(";")

    @property
    def info(self):
        return self.vcf._parse_info(self._text(7), str(self))

    @property
    def format(self):
        return self._text(8).split(":")

    @property
    def samples(self):
        return self.vcf._samples

    def __getitem__(self, key):
        column = self._text(self.vcf._sample2column[key])
        return self.vcf._parse_sample(column, self.format, self.alt, str(self))


class asVCFRecord(Parser):
    """converts a :term:`tabix row` into a VCF record."""

    def __init__(self, vcffile):
        super().__init__()
        self.vcffile = vcffile

    def _parse(self, line):
        record = VCFRecord(self.vcffile)
        record._load(line)
        return record


class VCF(object):

    # types
    NT_UNKNOWN = 0
    NT_NUMBER = 1
    NT_ALLELES = 2
    NT_NR_ALLELES = 3
    NT_GENOTYPES = 4
    NT_PHASED_GENOTYPES = 5

    _errors = {
        0: "UNKNOWN_FORMAT_STRING:Unknown file format identifier",
        1: "BADLY_FORMATTED_FORMAT_STRING:Formatting error in the format string",
        2: "BADLY_FORMATTED_HEADING:Did not find 9 required headings (CHROM, POS, ..., FORMAT) %s",
        3: "BAD_NUMBER_OF_COLUMNS:Wrong number of columns found (%s)",
        4: "POS_NOT_NUMERICAL:Position column is not numerical",
        5: "UNKNOWN_CHAR_IN_REF:Unknown character in reference field",
        6: "V33_BAD_REF:Reference should be single-character in v3.3 VCF",
        7: "V33_BAD_ALLELE:Cannot interpret allele for v3.3 VCF",
        8: "POS_NOT_POSITIVE:Position field must be >0",
        9: "QUAL_NOT_NUMERICAL:Quality field must be numerical, or '.'",
        10: "ERROR_INFO_STRING:Error while parsing info field",
        11: "ERROR_UNKNOWN_KEY:Unknown key (%s) found in formatted field (info; format; or filter)",
        12: "ERROR_FORMAT_NOT_NUMERICAL:Expected integer or float in formatted field; got %s",
        13: "ERROR_FORMAT_NOT_CHAR:Eexpected character in formatted field; got string",
        14: "FILTER_NOT_DEFINED:Identifier (%s) in filter found which was not defined in header",
        15: "FORMAT_NOT_DEFINED:Identifier (%s) in format found which was not defined in header",
        16: "BAD_NUMBER_OF_VALUES:Found too many of values in sample column (%s)",
        17: "BAD_NUMBER_OF_PARAMETERS:Found unexpected number of parameters (%s)",
        18: "BAD_GENOTYPE:Cannot parse genotype (%s)",
        19: "V40_BAD_ALLELE:Bad allele found for v4.0 VCF (%s)",
        20: "MISSING_REF:Reference allele missing",
        21: "V33_UNMATCHED_DELETION:Deleted sequence does not match reference (%s)",
        22: "V40_MISSING_ANGLE_BRACKETS:Format definition is not deliminted by angular brackets",
        23: "FORMAT_MISSING_QUOTES:Description field in format definition is not surrounded by quotes",
        24: "V40_FORMAT_MUST_HAVE_NAMED_FIELDS:Fields in v4.0 VCF format definition must have named fields",
        25: "HEADING_NOT_SEPARATED_BY_TABS:Heading line appears separated by spaces, not tabs",
        26: "WRONG_REF:Wrong reference %s",
        27: "ERROR_TRAILING_DATA:Numerical field ('%s') has semicolon-separated trailing data",
        28: "BAD_CHR_TAG:Error calculating chr tag for %s",
        29: "ZERO_LENGTH_ALLELE:Found zero-length allele",
        30: "MISSING_INDEL_ALLELE_REF_BASE:Indel alleles must begin with single reference base",
        31: "ZERO_FOR_NON_FLAG_FIELD: number set to 0, but type is not 'FLAG'",
        32: "ERROR_FORMAT_NOT_INTEGER:Expected integer in formatted field; got %s",
        33: "ERROR_FLAG_HAS_VALUE:Flag fields should not have a value",
    }

    _required = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]

    # version number; 33=v3.3; 40=v4.0
    _version = 40
    _leftalign = False
    _reference = None

    # regions to include; None includes everything
    _regions = None

    _lineno = -1
    _line = None
    _lines = None

    encoding = "ascii"
    tabixfile = None

    def __init__(self, _copy=None, reference=None, regions=None, lines=None, leftalign=False):
        # make error identifiers accessible by name
        for id, error in self._errors.items():
            setattr(self, error.split(":")[0], id)

        # tag-value pairs; tags are not unique; does not include fileformat,
        # INFO, FILTER or FORMAT fields
        self._header = []
        self._info = {}
        self._filter = {}
        self._format = {}
        self._samples = []
        self._sample2column = {}
        self._ignored_errors = {self.ERROR_UNKNOWN_KEY, self.ZERO_FOR_NON_FLAG_FIELD}
        self._warn_errors = set()

        if _copy is not None:
            self._leftalign = _copy._leftalign
            self._header = _copy._header[:]
            self._version = _copy._version
            self._info = copy.deepcopy(_copy._info)
            self._filter = copy.deepcopy(_copy._filter)
            self._format = copy.deepcopy(_copy._format)
            self._samples = _copy._samples[:]
            self._sample2column = copy.deepcopy(_copy._sample2column)
            self._ignored_errors = copy.deepcopy(_copy._ignored_errors)
            self._warn_errors = copy.deepcopy(_copy._warn_errors)
            self._reference = _copy._reference
            self._regions = _copy._regions
        if reference:
            self._reference = reference
        if regions:
            self._regions = regions
        if leftalign:
            self._leftalign = leftalign
        self._lines = lines

    def error(self, line, error, opt=None):
        if error in self._ignored_errors or error in self._warn_errors:
            return
        label, message = self._errors[error].split(":")
        if opt:
            message = message % opt
        raise ValueError(
            "%s in line %s: '%s'\nError %s: %s\n" % (message, self._lineno, line, label, message)
        )

    def parse_format(self, line, format, filter=False):
        if self._version == 40:
            if not format.startswith("<"):
                self.error(line, self.V40_MISSING_ANGLE_BRACKETS)
                format = "<" + format
            if not format.endswith(">"):
                self.error(line, self.V40_MISSING_ANGLE_BRACKETS)
                format += ">"
            format = format[1:-1]
        data = {"id": None, "number": None, "type": None, "descr": None}
        idx = 0
        while format.strip():
            first, _, rest = format.strip().partition(",")
            if "=" not in first or ('"' in first and first.find("=") > first.find('"')):
                if self._version == 40:
                    self.error(line, self.V40_FORMAT_MUST_HAVE_NAMED_FIELDS)
                if idx == 4:
                    self.error(line, self.BADLY_FORMATTED_FORMAT_STRING)
                first = ["ID=", "Number=", "Type=", "Description="][idx] + first
            if first.startswith("ID="):
                data["id"] = first.split("=")[1]
            elif first.startswith("Number="):
                data["number"] = first.split("=")[1]
            elif first.startswith("Type="):
                data["type"] = first.split("=")[1]
            elif first.startswith("Description="):
                elts = format.split('"')
                if len(elts) < 3:
                    self.error(line, self.FORMAT_MISSING_QUOTES)
                    elts = first.split("=") + [rest]
                data["descr"] = elts[1]
                rest = '"'.join(elts[2:])
                if rest.startswith(","):
                    rest = rest[1:]
            else:
                self.error(line, self.BADLY_FORMATTED_FORMAT_STRING)
            format = rest
            idx += 1
            if filter and idx == 1:
                idx = 3  # skip number and type fields for FILTER format strings
        if not data["id"]:
            self.error(line, self.BADLY_FORMATTED_FORMAT_STRING)
        if not data["type"] and not data["number"]:
            # fine, ##filter format
            return FORMAT(data["id"], self.NT_NUMBER, 0, "Flag", data["descr"], ".")
        if data["type"] not in ["Integer", "Float", "Character", "String", "Flag"]:
            self.error(line, self.BADLY_FORMATTED_FORMAT_STRING)
        # Do NOT use arbitrary int/float as missing value
        missing = None if data["type"] in ["Integer", "Float"] else "."
        number = data["number"]
        if not number:
            self.error(line, self.BADLY_FORMATTED_FORMAT_STRING)
        t = None
        try:
            n = int(number)
            t = self.NT_NUMBER
        except ValueError:
            n = -1
            if number == ".":
                t = self.NT_UNKNOWN
            elif number in ("#alleles", "A"):
                t = self.NT_ALLELES
            elif number == "#nonref_alleles":
                t = self.NT_NR_ALLELES
            elif number in ("#genotypes", "G"):
                t = self.NT_GENOTYPES
            elif number == "#phased_genotypes":
                t = self.NT_PHASED_GENOTYPES
            else:
                self.error(line, self.BADLY_FORMATTED_FORMAT_STRING)
        # if number is 0 - type must be Flag
        if n == 0 and data["type"] != "Flag":
            self.error(line, self.ZERO_FOR_NON_FLAG_FIELD)
            data["type"] = "Flag"

        return FORMAT(data["id"], t, n, data["type"], data["descr"], missing)

    def format_format(self, fmt, filter=False):
        values = [("ID", fmt.id)]
        if fmt.number is not None and not filter:
            if fmt.numbertype == self.NT_UNKNOWN:
                nmb = "."
            elif fmt.numbertype == self.NT_NUMBER:
                nmb = str(fmt.number)
            elif fmt.numbertype == self.NT_ALLELES:
                nmb = "#alleles"
            elif fmt.numbertype == self.NT_NR_ALLELES:
                nmb = "#nonref_alleles"
            elif fmt.numbertype == self.NT_GENOTYPES:
                nmb = "#genotypes"
            elif fmt.numbertype == self.NT_PHASED_GENOTYPES:
                nmb = "#phased_genotypes"
            else:
                raise ValueError("Unknown number type encountered: %s" % fmt.numbertype)
            values.append(("Number", nmb))
            values.append(("Type", fmt.type))
        values.append(("Description", '"' + fmt.description + '"'))
        if self._version == 33:
            return ",".join([v for k, v in values])
        return "<" + ",".join(["%s=%s" % (k, v) for (k, v) in values]) + ">"

    def get_expected(self, format, formatdict, alt):
        fmt = formatdict[format]
        if fmt.numbertype == self.NT_UNKNOWN:
            return -1
        if fmt.numbertype == self.NT_NUMBER:
            return fmt.number
        if fmt.numbertype == self.NT_ALLELES:
            return len(alt) + 1
        if fmt.numbertype == self.NT_NR_ALLELES:
            return len(alt)
        if fmt.numbertype == self.NT_GENOTYPES:
            return ((len(alt) + 1) * (len(alt) + 2)) // 2
        if fmt.numbertype == self.NT_PHASED_GENOTYPES:
            return (len(alt) + 1) * (len(alt) + 1)
        return 0

    def _add_definition(self, formatdict, key, data, line):
        if key in formatdict:
            return
        self.error(line, self.ERROR_UNKNOWN_KEY, key)
        number, type, missing = -1, "String", "."
        if data is None:
            number, type = 0, "Flag"
        elif len(data) > 0 and isinstance(data[0], float):
            type, missing = "Float", None
        elif len(data) > 0 and isinstance(data[0], int):
            type, missing = "Integer", None
        numbertype = self.NT_NUMBER if data is None else self.NT_UNKNOWN
        formatdict[key] = FORMAT(key, numbertype, number, type, "(Undefined tag)", missing)

    def format_formatdata(self, data, format, key=True, value=True, separator=":"):
        output, sdata = [], []
        if isinstance(data, list):  # for FORMAT field, make data with dummy values
            data = {k: [] for k in data}
        # convert missing values; and silently add definitions if required
        for k in data:
            self._add_definition(format, k, data[k], "(output)")
            for idx, v in enumerate(data[k]):
                if v == format[k].missingvalue:
                    data[k][idx] = "."
        # make sure GT comes first; and ensure fixed ordering; also convert GT data back to string
        for k in data:
            if k != "GT":
                sdata.append((k, data[k]))
        sdata.sort()
        if "GT" in data:
            sdata = [("GT", map(self.convertGTback, data["GT"]))] + sdata
        for k, v in sdata:
            if v == []:
                v = None
            if key and value:
                if v is not None:
                    output.append(k + "=" + ",".join(map(str, v)))
                else:
                    output.append(k)
            elif key:
                output.append(k)
            elif value:
                if v is not None:
                    output.append(",".join(map(str, v)))
                else:
                    output.append(".")  # should not happen
        # snip off trailing missing data
        while len(output) > 1:
            if output[-1].replace(",", "").replace(".", ""):
                break
            output = output[:-1]
        return separator.join(output)

    def enter_default_format(self):
        for f in [
            FORMAT("GT", self.NT_NUMBER, 1, "String", "Genotype", "."),
            FORMAT("DP", self.NT_NUMBER, 1, "Integer",
                   "Read depth at this position for this sample", -1),
            FORMAT("FT", self.NT_NUMBER, 1, "String", "Sample Genotype Filter", "."),
            FORMAT("GL", self.NT_UNKNOWN, -1, "Float", "Genotype likelihoods", "."),
            FORMAT("GLE", self.NT_UNKNOWN, -1, "Float", "Genotype likelihoods", "."),
            FORMAT("GQ", self.NT_NUMBER, 1, "Integer", "Genotype Quality", -1),
            FORMAT("PL", self.NT_GENOTYPES, -1, "Integer",
                   "Phred-scaled genotype likelihoods", "."),
            FORMAT("GP", self.NT_GENOTYPES, -1, "Float", "Genotype posterior probabilities", "."),
            FORMAT("HQ", self.NT_UNKNOWN, -1, "Integer", "Haplotype Quality", -1),
            FORMAT("PS", self.NT_UNKNOWN, -1, "Integer", "Phase set", "."),
            FORMAT("PQ", self.NT_NUMBER, 1, "Integer", "Phasing quality", -1),
            FORMAT("EC", self.NT_ALLELES, 1, "Integer", "Expected alternate allel counts", -1),
            FORMAT("MQ", self.NT_NUMBER, 1, "Integer", "RMS mapping quality", -1),
        ]:
            self._format.setdefault(f.id, f)

    def parse_header(self, line):
        assert line.startswith("##")
        key, _, value = line[2:].partition("=")
        key, value = key.strip(), value.strip()
        if key == "fileformat":
            if value == "VCFv3.3":
                self._version = 33
            elif value in ("VCFv4.0", "VCFv4.1", "VCFv4.2"):
                self._version = 40
            else:
                self.error(line, self.UNKNOWN_FORMAT_STRING)
        elif key == "INFO":
            f = self.parse_format(line, value)
            self._info[f.id] = f
        elif key == "FILTER":
            f = self.parse_format(line, value, filter=True)
            self._filter[f.id] = f
        elif key == "FORMAT":
            f = self.parse_format(line, value)
            self._format[f.id] = f
        else:
            # keep other keys in the header field
            self._header.append((key, value))

    def write_header(self, stream):
        stream.write("##fileformat=VCFv%s.%s\n" % (self._version // 10, self._version % 10))
        for key, value in self._header:
            stream.write("##%s=%s\n" % (key, value))
        for var, label in [
            (self._info, "INFO"), (self._filter, "FILTER"), (self._format, "FORMAT")
        ]:
            for f in var.values():
                format = self.format_format(f, filter=(label == "FILTER"))
                stream.write("##%s=%s\n" % (label, format))

    def parse_heading(self, line):
        assert line.startswith("#")
        assert not line.startswith("##")
        headings = line[1:].split("\t")
        # test for 8, as FORMAT field might be missing
        if len(headings) == 1 and len(line[1:].split()) >= 8:
            self.error(line, self.HEADING_NOT_SEPARATED_BY_TABS)
            headings = line[1:].split()

        for i, s in enumerate(self._required):
            if len(headings) <= i or headings[i] != s:
                if len(headings) <= i:
                    err = "(%sth entry not found)" % (i + 1)
                else:
                    err = "(found %s, expected %s)" % (headings[i], s)
                # allow FORMAT column to be absent
                if len(headings) == 8:
                    headings.append("FORMAT")
                else:
                    self.error(line, self.BADLY_FORMATTED_HEADING, err)

        self._samples = headings[9:]
        self._sample2column = {y: x + 9 for x, y in enumerate(self._samples)}

    def write_heading(self, stream):
        stream.write("#" + "\t".join(self._required + self._samples) + "\n")

    def convertGT(self, GTstring):
        if GTstring == ".":
            return ["."]
        try:
            gts = gtsRegEx.split(GTstring)
            if len(gts) == 1:
                return [int(gts[0])]
            if len(gts) != 2:
                raise ValueError()
            separator = GTstring[len(gts[0]):-len(gts[1])]
            if gts[0] == "." and gts[1] == ".":
                return [gts[0], separator, gts[1]]
            return [int(gts[0]), separator, int(gts[1])]
        except ValueError:
            self.error(self._line, self.BAD_GENOTYPE, GTstring)
            return [".", "|", "."]

    def convertGTback(self, GTdata):
        return "".join(map(str, GTdata))

    def parse_formatdata(self, key, value, formatdict, line):
        # To do: check that the right number of values is present
        f = formatdict.get(key, None)
        if f is None:
            self._add_definition(formatdict, key, value, line)
            f = formatdict[key]
        if f.type == "Flag":
            if value is not None:
                self.error(line, self.ERROR_FLAG_HAS_VALUE)
            return []
        values = value.split(",")
        # deal with trailing data in some early VCF files
        if f.type in ["Float", "Integer"] and ";" in values[-1]:
            self.error(line, self.ERROR_TRAILING_DATA, values[-1])
            values[-1] = values[-1].split(";")[0]
        if f.type == "Integer":
            for idx, v in enumerate(values):
                try:
                    values[idx] = f.missingvalue if v == "." else int(v)
                except ValueError:
                    self.error(line, self.ERROR_FORMAT_NOT_INTEGER, "%s=%s" % (key, str(values)))
                    return [0] * len(values)
            return values
        elif f.type == "String":
            self._line = line
            if f.id == "GT":
                values = list(map(self.convertGT, values))
            return values
        elif f.type == "Character":
            for v in values:
                if len(v) != 1:
                    self.error(line, self.ERROR_FORMAT_NOT_CHAR)
            return values
        elif f.type == "Float":
            for idx, v in enumerate(values):
                if v == ".":
                    values[idx] = f.missingvalue
            try:
                return list(map(float, values))
            except (TypeError, ValueError):
                self.error(line, self.ERROR_FORMAT_NOT_NUMERICAL, "%s=%s" % (key, str(values)))
                return [0.0] * len(values)
        else:
            # can't happen
            self.error(line, self.ERROR_INFO_STRING)

    def _parse_info(self, column, line):
        """Dictionary of keys, and list of values."""
        info = {}
        if column != ".":
            for blurp in column.split(";"):
                elts = blurp.split("=")
                v = None
                if len(elts) == 2:
                    v = elts[1]
                elif len(elts) > 2:
                    self.error(line, self.ERROR_INFO_STRING)
                info[elts[0]] = self.parse_formatdata(elts[0], v, self._info, line)
        return info

    def _parse_sample(self, column, format, alt, line):
        values = column.split(":")
        if len(values) > len(format):
            self.error(
                line,
                self.BAD_NUMBER_OF_VALUES,
                "(found %s values in element %s; expected %s)" % (len(values), column, len(format)),
            )
        result = {}
        for idx, key in enumerate(format):
            expected = self.get_expected(key, self._format, alt)
            if idx < len(values):
                value = values[idx]
            elif expected == -1:
                value = "."
            else:
                value = ",".join(["."] * expected)

            data = self.parse_formatdata(key, value, self._format, line)
            if expected != -1 and len(data) != expected:
                self.error(
                    line,
                    self.BAD_NUMBER_OF_PARAMETERS,
                    "id=%s, expected %s parameters, got %s" % (key, expected, data),
                )
                if len(data) < expected:
                    data += [data[-1]] * (expected - len(data))
                data = data[:expected]
            result[key] = data
        return result

    def inregion(self, chrom, pos):
        if not self._regions:
            return True
        for r in self._regions:
            if r[0] == chrom and r[1] <= pos < r[2]:
                return True
        return False

    def parse_data(self, line, lineparse=False):
        cols = line.split("\t")
        if len(cols) != len(self._samples) + 9:
            # gracefully deal with absent FORMAT column
            # and those missing samples
            if len(cols) == 8:
                cols.append("")
            else:
                self.error(
                    line,
                    self.BAD_NUMBER_OF_COLUMNS,
                    "expected %s for %s samples (%s), got %s"
                    % (len(self._samples) + 9, len(self._samples), self._samples, len(cols)),
                )

        chrom = cols[0]

        # get 0-based position
        try:
            pos = int(cols[1]) - 1
        except (IndexError, ValueError):
            self.error(line, self.POS_NOT_NUMERICAL)
        if pos < 0:
            self.error(line, self.POS_NOT_POSITIVE)

        # implement filtering
        if not self.inregion(chrom, pos):
            return None

        # end of first-pass parse for sortedVCF
        if lineparse:
            return chrom, pos, line

        ref = cols[3].upper()
        if ref == ".":
            self.error(line, self.MISSING_REF)
            if self._version == 33:
                ref = get_sequence(chrom, pos, pos + 1, self._reference)
            else:
                ref = ""
        else:
            for c in ref:
                if c not in "ACGTN":
                    self.error(line, self.UNKNOWN_CHAR_IN_REF)
            if "N" in ref:
                ref = get_sequence(chrom, pos, pos + len(ref), self._reference)

        # make sure reference is sane
        if self._reference:
            left = max(0, pos - 100)
            leftflank = get_sequence(chrom, left, pos + len(ref), self._reference)
            faref = leftflank[pos - left:]
            if faref != ref:
                self.error(line, self.WRONG_REF, "(reference is %s, VCF says %s)" % (faref, ref))
            ref = faref

        # convert v3.3 to v4.0 alleles below
        alt = [] if cols[4] == "." else cols[4].upper().split(",")

        qual = -1.0
        if cols[5] != ".":
            try:
                qual = float(cols[5])
            except ValueError:
                self.error(line, self.QUAL_NOT_NUMERICAL)

        # postpone checking that filters exist.  Encode missing filter or no filtering as empty list
        filter = [] if cols[6] in (".", "PASS", "0") else cols[6].split(";")

        info = self._parse_info(cols[7], line)

        # Gracefully deal with absent FORMAT column
        format = [] if cols[8] == "" else cols[8].split(":")

        # check: all filters are defined
        for f in filter:
            if f not in self._filter:
                self.error(line, self.FILTER_NOT_DEFINED, f)

        # check: format fields are defined
        if self._format:
            for f in format:
                if f not in self._format:
                    self.error(line, self.FORMAT_NOT_DEFINED, f)

        if self._version == 33:
            pos, ref, alt = self._convert_v33(line, chrom, pos, ref, alt)
        else:
            # format v4.0 -- just check for nucleotides
            for allele in alt:
                if not alleleRegEx.match(allele):
                    self.error(line, self.V40_BAD_ALLELE, allele)

        # check for leading nucleotide in indel calls
        for allele in alt:
            if len(allele) != len(ref):
                if len(allele) == 0:
                    self.error(line, self.ZERO_LENGTH_ALLELE)
                if (
                    ref[0].upper() != allele[0].upper()
                    and "N" not in (ref[0] + allele[0]).upper()
                ):
                    self.error(line, self.MISSING_INDEL_ALLELE_REF_BASE)

        # left-align alleles, if a reference is available
        if self._leftalign and self._reference:
            while left < pos:
                movable = True
                for allele in alt:
                    if len(allele) > len(ref):
                        longest, shortest = allele, ref
                    else:
                        longest, shortest = ref, allele
                    if (
                        len(longest) == len(shortest)
                        or longest[:len(shortest)].upper() != shortest.upper()
                    ):
                        movable = False
                    if longest[-1].upper() != longest[len(shortest) - 1].upper():
                        movable = False
                if not movable:
                    break
                ref = ref[:-1]
                alt = [allele[:-1] for allele in alt]
                if min([len(allele) for allele in alt]) == 0 or len(ref) == 0:
                    ref = leftflank[pos - left - 1] + ref
                    alt = [leftflank[pos - left - 1] + allele for allele in alt]
                    pos -= 1

        d = {
            "chrom": chrom,
            "pos": pos,  # return 0-based position
            "id": cols[2],
            "ref": ref,
            "alt": alt,
            "qual": qual,
            "filter": filter,
            "info": info,
            "format": format,
        }
        samples = [self._parse_sample(sample, format, alt, line) for sample in cols[9:]]
        d.update(zip(self._samples, samples))
        return d

    def _convert_v33(self, line, chrom, pos, ref, alt):
        """Position and alleles as version 4.0 writes them."""
        if len(ref) != 1:
            self.error(line, self.V33_BAD_REF)
        newalts = []
        have_deletions = False
        for a in alt:
            if len(a) == 1:
                a = a + ref[1:]  # SNP; add trailing reference
            elif a.startswith("I"):
                # insertion just beyond pos; add first and trailing reference
                a = ref[0] + a[1:] + ref[1:]
            elif a.startswith("D"):  # allow D<seq> and D<num>
                have_deletions = True
                deleted = a[1:]
                size = int(deleted) if deleted.isdigit() else len(deleted)
                if len(ref) < size:  # add to reference if necessary
                    addns = get_sequence(chrom, pos + len(ref), pos + size, self._reference)
                    if (
                        not deleted.isdigit()
                        and not deleted.endswith(addns)
                        and addns != "N" * len(addns)
                    ):
                        expected = get_sequence(chrom, pos, pos + size, self._reference)
                        self.error(
                            line,
                            self.V33_UNMATCHED_DELETION,
                            "(deletion is %s, reference is %s)" % (a, expected),
                        )
                    ref += addns
                    newalts = [na + addns for na in newalts]
                a = ref[size:]  # new deletion, deleting from pos
            else:
                self.error(line, self.V33_BAD_ALLELE)
            newalts.append(a)
        alt = newalts
        # deletion alleles exist, add dummy 1st reference allele, and account for leading base
        if have_deletions:
            if pos == 0:
                # we can't have a leading nucleotide at (1-based) position 1
                addn = get_sequence(chrom, pos + len(ref), pos + len(ref) + 1, self._reference)
                ref += addn
                alt = [allele + addn for allele in alt]
            else:
                addn = get_sequence(chrom, pos - 1, pos, self._reference)
                ref = addn + ref
                alt = [addn + allele for allele in alt]
                pos -= 1
        return pos, ref, alt

    def write_data(self, stream, data):
        required = [
            "chrom", "pos", "id", "ref", "alt", "qual", "filter", "info", "format"
        ] + self._samples
        for k in required:
            if k not in data:
                raise ValueError("Required key %s not found in data" % str(k))
        alt = ",".join(data["alt"]) or "."
        if data["filter"] is None:
            filter = "."
        elif data["filter"] == []:
            filter = "0" if self._version == 33 else "PASS"
        else:
            filter = ";".join(data["filter"])
        qual = "." if data["qual"] == -1 else str(data["qual"])

        output = [
            data["chrom"],
            str(data["pos"] + 1),  # change to 1-based position
            data["id"],
            data["ref"],
            alt,
            qual,
            filter,
            self.format_formatdata(data["info"], self._info, separator=";"),
            self.format_formatdata(data["format"], self._format, value=False),
        ]
        for s in self._samples:
            output.append(self.format_formatdata(data[s], self._format, key=False))

        stream.write("\t".join(output) + "\n")

    def _parse_header(self, stream):
        self._lineno = 0
        line = ""
        for line in stream:
            line = force_str(line, self.encoding)
            self._lineno += 1
            if line.startswith("##"):
                self.parse_header(line.strip())
            elif line.startswith("#"):
                self.parse_heading(line.strip())
                self.enter_default_format()
            else:
                break
        return line

    def _parse(self, line, stream):
        # deal with files with header only
        if line.startswith("##"):
            return
        if line.strip():
            d = self.parse_data(line.strip())
            if d:
                yield d
        for line in stream:
            self._lineno += 1
            if self._lines and self._lineno > self._lines:
                return
            d = self.parse_data(line.strip())
            if d:
                yield d

    def getsamples(self):
        """List of samples in VCF file"""
        return self._samples

    def setsamples(self, samples):
        """List of samples in VCF file"""
        self._samples = samples

    def getheader(self):
        """List of header key-value pairs (strings)"""
        return self._header

    def setheader(self, header):
        """List of header key-value pairs (strings)"""
        self._header = header

    def getinfo(self):
        """Dictionary of ##INFO tags, as VCF.FORMAT values"""
        return self._info

    def setinfo(self, info):
        """Dictionary of ##INFO tags, as VCF.FORMAT values"""
        self._info = info

    def getformat(self):
        """Dictionary of ##FORMAT tags, as VCF.FORMAT values"""
        return self._format

    def setformat(self, format):
        """Dictionary of ##FORMAT tags, as VCF.FORMAT values"""
        self._format = format

    def getfilter(self):
        """Dictionary of ##FILTER tags, as VCF.FORMAT values"""
        return self._filter

    def setfilter(self, filter):
        """Dictionary of ##FILTER tags, as VCF.FORMAT values"""
        self._filter = filter

    def setversion(self, version):
        if version != 33 and version != 40:
            raise ValueError("Can only handle v3.3 and v4.0 VCF files")
        self._version = version

    def setregions(self, regions):
        self._regions = regions

    def setreference(self, ref):
        """Provide a reference sequence; a Python class supporting a fetch(chromosome, start, end)
        method, e.g. PySam.FastaFile"""
        self._reference = ref

    def ignoreerror(self, errorstring):
        try:
            self._ignored_errors.add(self.__dict__[errorstring])
        except KeyError:
            raise ValueError("Invalid error string: %s" % errorstring)

    def warnerror(self, errorstring):
        try:
            self._warn_errors.add(self.__dict__[errorstring])
        except KeyError:
            raise ValueError("Invalid error string: %s" % errorstring)

    def parse(self, stream):
        """Parse a stream of VCF-formatted lines.  Initializes class instance and return generator"""
        last_line = self._parse_header(stream)
        # now return a generator that does the actual work.  In this way the pre-processing is done
        # before the first piece of data is yielded
        return self._parse(last_line, stream)

    def write(self, stream, datagenerator):
        """Writes a VCF file to a stream, using a data generator (or list)"""
        self.writeheader(stream)
        for data in datagenerator:
            self.write_data(stream, data)

    def writeheader(self, stream):
        """Writes a VCF header"""
        self.write_header(stream)
        self.write_heading(stream)

    def compare_calls(self, pos1, ref1, alt1, pos2, ref2, alt2):
        """Utility function: compares two calls for equality"""
        # a variant should always be assigned to a unique position, one base before
        # the leftmost position of the alignment gap.  If this rule is implemented
        # correctly, the two positions must be equal for the calls to be identical.
        if pos1 != pos2:
            return False

        def trim(ref, alt):
            while ref and alt and ref[-1] == alt[-1]:
                ref, alt = ref[:-1], alt[:-1]
            return alt

        return trim(ref1, alt1) == trim(ref2, alt2)

    def connect(self, filename, encoding="ascii"):
        """connect to tabix file."""
        self.encoding = encoding
        self.tabixfile = Tabixfile(filename, encoding=encoding)
        self._parse_header(self.tabixfile.header)

    def __del__(self):
        self.close()

    def close(self):
        if self.tabixfile:
            self.tabixfile.close()
            self.tabixfile = None

    def fetch(self, reference=None, start=None, end=None, region=None):
        """Parse a stream of VCF-formatted lines.
        Initializes class instance and return generator"""
        return self.tabixfile.fetch(reference, start, end, region, parser=asVCFRecord(self))

    def validate(self, record):
        """validate vcf record.

        returns a validated record.
        """
        raise NotImplementedError("needs to be checked")
