#!/usr/bin/env python3
"""B09 WP113 (F488) oracle of the compiler and of the DFA matcher of the library of EMBOSS 6.6.0 (ajRegComp / ajRegExecall = pcre_compile / pcre_dfa_exec of the bundled PCRE 7.9, libepcre.so.7, no options, the result vector of AJAX: 30 integers):
expressions of the whole syntax of PCRE (a written list, and expressions made from a grammar of atoms and of a grammar of sequence patterns), each searched in several subjects.
TSV (gzip): pattern TAB subject TAB result; a text is written with the escapes \\\\ \\t \\n \\r and \\xHH for the other control and non-ASCII characters; the result is `E position message` (pcre_compile refuses the expression) or
`D code start,end start,end ...`: the return value of pcre_dfa_exec (the number of matches; 0: more than the vector holds; -1: no match; -16 / -17 / -20: an item the DFA algorithm does not know, a condition on a group, a recursion with too many ends) and the matches, longest first.
B09 WP113b (R15-13b): the classes that the state list of the library treats in a way of its own are part of the set: repeated atomic and possessive groups (duplicate matches, the order of the states), the bytes 0x80 - 0xBF (the matcher counts them
as continuation bytes also without UTF-8), look-behind branches with an option setting, the compile errors of the second pass, the workspace error -19. The subject is passed in a heap block: the matcher compares pointers before the start of the
subject, and the address of a static Python object would make the result depend on the address.
Usage: python3 scripts/alignment/generate_emboss_pcre_dfa_oracle.py OUT.tsv.gz [n=2500] [seed=1]      (OUT is a relative file name in the current directory; needs /usr/lib/emboss/lib/libepcre.so.7 of the EMBOSS 6.6.0 package)"""
import ctypes, gzip, os, random, sys

L = ctypes.CDLL('/usr/lib/emboss/lib/libepcre.so.7')
L.epcre_compile.restype = ctypes.c_void_p
L.epcre_compile.argtypes = [ctypes.c_char_p, ctypes.c_int, ctypes.POINTER(ctypes.c_char_p), ctypes.POINTER(ctypes.c_int), ctypes.c_void_p]
L.epcre_dfa_exec.restype = ctypes.c_int
L.epcre_dfa_exec.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.c_int]

ATOMS=['a','b','c','.','\\d','\\w','\\s','\\S','[abc]','[^a]','[a-c]','[[:alpha:]]','\\b','\\B','^','$','\\A','\\Z','\\z','\\G','x','\\1','\\2','(?R)','(?1)','(?2)','\\R','\\h','\\v','\\n','\\t','\\x41','\\0','\\K','\\C','(?#c)','(?i)','(?-i)','(?m)','(?s)','(?x)','(?U)','(?:','(?=','(?!','(?<=','(?<!','(?>','(','(?P<n>','(?<m>',"(?'q'",'(?P=n)','(?&n)','\\k<n>','\\g{1}','\\g{-1}','\\g<1>','(?(1)','(?(R)','(?(?=a)','(?(DEFINE)','(?|','(*FAIL)','(*COMMIT)','(*ACCEPT)','(*UTF8)','(*CR)','(*ANYCRLF)','(?C1)','\\Q','\\E','\\p{L}','\\X','\\c','\\','{','}',']','[',',','-','#',' ','|','|',')',')','\\L','\\g','\\8','\\400','\\x{41}','\\x{100}','(?R','(?+1)','(?-1)','(?-','(?P','(?<','(?(','[a-','[]a]','[[:^digit:]]','[[.a.]]','\\Qab\\E']
QUANT=['*','+','?','{2}','{1,2}','{2,}','{,2}','*?','+?','??','*+','++','{2,1}','{99999}','{1,2}?','{1,2}+','']
SUBJ=['','a','aaa','abc','abcabc','aab','ba','a b','a\nb','\n','ab\r\ncd','Abc','xaxbxc','123','a1_ b','abab','aaaaaaaaaaaaaaaaaaaaaaaa','bca']

CURATED = [
    # literals, escapes, classes
    'abc', 'a.c', 'a\\.c', '[abc]+', '[^abc]+', '[a-c]{2,3}', '[[:digit:]]+', '[[:alpha:]]+', '[[:^alpha:]]+', '[]a]+', '[^]a]+', '[a\\]]+', '\\d+', '\\D+', '\\w+', '\\W+', '\\s+', '\\S+', '\\h+', '\\v+', '\\R', '\\x41+', '\\x{41}', '\\101', '\\0', '\\cA', '\\e', '\\a', '\\f',
    '\\Qa.b\\E+', '\\Qa.b', 'a\\Eb', '[\\Qa-z\\E]+', '[a-\\d]', '[\\d-z]', '[z-a]', '[a-a]', '[[:foo:]]', '[[.a.]]', '[[=a=]]', '[a', '[', ']', 'a]', '\\', 'a\\', '\\c', '\\x{100}', '\\x{FFFFFFFF}', '\\400', '\\8', '\\p{L}', '\\X', '\\N', '\\u', '\\L',
    # quantifiers
    'a*', 'a+', 'a?', 'a*?', 'a+?', 'a??', 'a*+', 'a++', 'a?+', 'a{2}', 'a{2,}', 'a{2,3}', 'a{2,3}?', 'a{2,3}+', 'a{,3}', 'a{2,1}', 'a{65536}', 'a{65535}', 'a{0}', 'a{0,0}b', '(ab){2,3}', '(ab)*', '(ab)+?', '(?:ab)*+', '*a', '+a', '?a', '{2}a', 'a**', 'a+*', 'a?*', 'a{2}{3}', '(?i)a*', '(?U)a*', '(?U)a*?', '(?U)a+', '(?U:a+)b',
    # anchors and boundaries
    '^abc', 'abc$', '^abc$', '(?m)^abc$', '(?m)^', '(?m)$', '\\Aabc', 'abc\\z', 'abc\\Z', '\\bab', 'ab\\b', '\\Bb', '\\Ga', 'a\\G', '(?s).', '.', '(?s)a.b', 'a.b', '(*CR)a.b', '(*CRLF)a$', '(*ANYCRLF)^b', '(*ANY)a.b', '(*LF)a.b', '(*BSR_ANYCRLF)\\R', '(*BSR_UNICODE)\\R', '(*UTF8)a', '(*FOO)a', '(*CR)(*ANY)a',
    # alternation and groups
    'a|b', 'a|', '|a', 'a||b', '(a|b)+', '(a|ab)(c|bcd)(d*)', '(?:a|b)c', '(a)(b)(c)', '(?<n>a)', '(?P<n>a)', "(?'n'a)", '(?<n>a)(?<n>b)', '(?J)(?<n>a)(?<n>b)', '(?<1a>a)', '(?<n a)', '(?<>a)', '(?P', '(?P=n)', '(?P>n)', '(?&n)(?<n>a)', '(?R)', '(?1)', '(?1)(a)', '(a)(?1)', '(a(?1)?b)', '(?+1)(a)', '(a)(?-1)', '(a)(?+1)', '(?-1)', '(?0)', '(?00)', '(?|(a)|(b))', '(?|(a)|(b))\\1', '(?:)', '()', '(?#comment)a', '(?#comment', 'a(?#x)*', '(?i)a', '(?-i)a', '(?i:a)b', '(?x) a b # c', '(?x) a [ b] # c\nd', '(?s)(?m)(?x)(?U)(?X)(?J)', '(?q)', '(?i', '(?-', '(?', '(', ')', 'a)', '(a', '(a))',
    # assertions
    'a(?=b)', 'a(?!b)', '(?<=a)b', '(?<!a)b', '(?<=a|bc)d', '(?<=a+)b', '(?<=\\d{2})b', '(?<=a{2})b', '(?<=\\bx)y', '(?<=a(?=b))c', '(?=a)a', '(?!)a', '(?!a)', '(?=)', '(?<=)', '(?<!)', '(?=a)*', '(?=a){2}', '(?!a)+', '(?<=a)?', '(?<=a\\C)', '(?<=ab|a)c', '(?<=(a))b', '(?<=\\R)a', '(?<=\\h)a', '(?>a+)b', '(?>a|ab)c', '(?>a)+', '(?>a*)*', '(?>(?:a|b)*)c',
    # conditions
    '(?(1)a|b)', '(a)?(?(1)b|c)', '(?(?=a)ab|c)', '(?(?!a)b|c)', '(?(?<=a)b|c)', '(?(R)a|b)', '(?(R1)a|b)', '(?(R&n)a|b)', '(?(DEFINE)(?<n>a))(?&n)', '(?(DEFINE)a|b)', '(?(DEFINE)a)+', '(?(<n>)a)', '(?(1)a|b|c)', '(?(0)a)', '(?(2)a)', '(?(', '(?(a)b)', '(?(?=a)', '(?(1)a',
    # backreferences, subroutines, recursion
    '(a)\\1', '(a)\\2', '\\1(a)', '(a)\\g1', '(a)\\g{1}', '(a)\\g{-1}', '(a)\\g{0}', '(a)\\g<1>', "(a)\\g'1'", '(?<n>a)\\k<n>', '(?<n>a)\\k{n}', "(?<n>a)\\k'n'", '\\k<n>', '\\k', '(a)\\g', '(a)\\g{', '\\g{1', '\\10', '\\11(a)', '(a)(b)(c)(d)(e)(f)(g)(h)(i)(j)\\10', '(a)|(b)\\2', '(a)\\1*', '(a)\\1{0}', '(?:(a)|b)\\1', '(\\((?:[^()]|(?1))*\\))', '\\((?:[^()]++|(?R))*\\)', '(a|(?R))', '(a|b(?R)c)+', '(?R)a', 'a(?R)', 'a(?R)?', '(?:a(?R)?)',
    # verbs, callouts, \K, \C
    '(*FAIL)', '(*F)a', 'a(*FAIL)|b', '(*COMMIT)a', '(*PRUNE)a', '(*SKIP)a', '(*THEN)a', '(*ACCEPT)', '(*ACCEPT:x)', '(*MARK:x)a', 'a\\Kb', 'a\\K', '\\C', 'a\\Cb', '(?C)a', '(?C1)a', '(?C255)a', '(?C256)a', '(?Ca)', '(?C1', 'a(?C)+',
    # classic patterns
    'A[CG]T', 'GA(T|C)A', '[AG]{2,4}T', '[^N]+', 'N{3,}', 'AT.{0,3}GC', '(AC){2,}', 'T{2}[AG]', 'A+?C', 'A*C', '(?i)acgt', '^[ACGT]+$', '[ACGT]{4}$', '\\bAT', 'GC\\b', 'A(?=T)', '(?<=A)T', 'AT|AG|AC', 'A|AT|ATG', '(A|AT)(G|TG)', 'a*b*c*', '(a*)*', '(a*)+', '(a+)+b', '(a|aa)+', '(a|aa)*b', '(?:a?){3}a{3}',
]

# the classes of B09 WP113b, one expression or more for each path of the library
QUIRKS = [
    '(?>a)+', '(?>a)*b', '(?>a|b)+', '(?>ab|a)+c', '(?>a+)+', '(?>a*)+b', '(?>a?){2,}', '(?>a){1,3}', '(?>a){2}', '(?>a)+?', '(?>a)++', '(?>a)*+a', '(a)++', '(a)*+', '(a){2,}+', '(?:ab)++', '(?:a|ab){1,3}+c', '(?>(?>a|b)+c)+', '((a)++b)*+', '(?>a*+|b++)+', '(?>a)+(?>b)+', '(x(?>a)+y)+',
    '(?>.)+', '(?>[^b])+', '(?>a.)+b', '(?>.{2})*', '(?>[^a]+)', '[^a]++', '(?>\\x80+)', '(?>.)(?>.)', '(?>.*)', '(a(?>.)b)+',
    '(?<=(?i)a)b', '(?<=a|(?-i)x)', '(?i)x(?<=a|(?-i)x)', '(?<=a|(?i)bc)d', '(?<=(?i)b|a)c', '(?i)(?<=a|b)c', '(?<!(?i)ab)c', '(?<=(?s).)a',
    '(?i)|(?-i)|(?(?=a)b)|', '(?i)|(?-i)|(?(?<!b)a){1}|', '(?i)|(?-i)|\\V(?(DEFINE)(?=(*FAIL))(?(R)))(?(?<!b)\\B[[:alpha:]])(?(?<!b)a(?s-i:(?!(?<!(?:a|b){2})))){1}|', '(?i)|(?-i)|(?(DEFINE)a)|a', '(?i)a{0}(?-i)b', '(?i)|(?-i)|(?s-i:a){0}',
    '\\k<n>(?#()(?<n>a)', '(?x)\\k<n>#(\\n(?<n>a)', '\\k<n>(?#())(?<n>a)', '(?|(a)|(b))\\k<n>(?<n>c)',
    '[a-\\Qz\\E]+', '[a-\\E-z]+', '[\\Qa\\E-z]+', '[^\\Q]\\E]+', '[a-\\Q]\\E]+', '[a-\\E]+', '[\\E^a]+', '[^\\Q\\Ea]+', '[[:alpha:]\\Q-\\E]+', '[a-\\b]+', '[a-\\R]+', '[a-\\X]+', '[z-\\Qa\\E]',
    '(*FOO)a', '(*MARK', '(*THEN', '(*FAIL:x)', 'a(*NOPE)b)', '(?<n>a', '(*ACCEPT)(', '(a)(?2)(*FOO)', '(?(2)a)(*FOO)', '(?<=a+)(*FOO)', '(?<=a+)\\2',
    '(?:a?){1300}', '(?:a?b?){800}', '(a?){700}', '(?:a?){600}', '(?:' + 'a|' * 1300 + 'a)', '(?1)' * 1400 + '(a)', '(?1)' * 900 + '(a)', '(?:' * 200 + 'a' + ')+' * 200, '(' * 700 + 'a' + ')' * 700,
]


def dfa_class(r, alpha='abc', inner=None):
    """an expression with a repeated atomic or possessive group (the classes of B09 WP113b); <inner>: the items besides the letters of <alpha>"""
    inner = inner or ['.', '[ab]', '[^a]', '[^b]', '\\w', '\\d', '\\W']

    def item(d):
        k = r.random()
        if k < 0.55: return r.choice(alpha)
        if k < 0.75 or d >= 2: return r.choice(inner)
        return group(d + 1)

    def repeated(d):
        a = item(d)
        if a.startswith('('):                                                # a group has its quantifier already
            return a
        return a + (r.choice(['*', '+', '?', '{2}', '{1,3}', '*?', '++', '*+', '?+', '{0,2}']) if r.random() < 0.3 else '')

    def body(d):
        return '|'.join(''.join(repeated(d) for _ in range(r.randint(1, 3))) for _ in range(r.choice([1, 1, 2, 2, 3])))

    def group(d):
        g = r.choice(['(?>%s)', '(?>%s)', '(?>%s)', '(%s)', '(?:%s)']) % body(d)
        if g.startswith('(?>'):
            return g + r.choice(['+', '+', '*', '{2,}', '{1,3}', '{2}', '{0,2}', '?', '+?', '*?', '++', '*+', ''])
        return g + r.choice(['++', '*+', '?+', '{1,3}+', '{2,}+', '{2}+', '+', '*'])

    p = r.choice(['', '', '', '^', r.choice(alpha)]) + group(0) + r.choice(['', '', r.choice(alpha), '$', r.choice(alpha) + r.choice(['*', '+', '?']), r.choice(inner)])
    if r.random() < 0.12: p += r.choice(['', '|']) + group(0)
    if r.random() < 0.08: p = '(?<=%s)' % r.choice(alpha) + p
    return p


def esc(s):
    o = []
    for ch in s:
        c = ord(ch)
        if ch == '\\': o.append('\\\\')
        elif ch == '\t': o.append('\\t')
        elif ch == '\n': o.append('\\n')
        elif ch == '\r': o.append('\\r')
        elif c < 32 or c > 126: o.append('\\x%02x' % c)
        else: o.append(ch)
    return ''.join(o)


def lib(p, s):
    err = ctypes.c_char_p(); pos = ctypes.c_int()
    h = L.epcre_compile(p.encode('latin-1'), 0, ctypes.byref(err), ctypes.byref(pos), None)
    if not h: return 'E %d %s' % (pos.value, err.value.decode())
    ov = (ctypes.c_int * 30)(*[-7] * 30)
    ws = (ctypes.c_int * 10000)()
    subject = ctypes.create_string_buffer(s.encode('latin-1'), len(s) + 1)                    # a heap block (see above)
    n = L.epcre_dfa_exec(h, None, subject, len(s), 0, 0, ov, 30, ws, 10000)
    if n > 0: return 'D %d ' % n + ' '.join('%d,%d' % (ov[2 * i], ov[2 * i + 1]) for i in range(n))
    return 'D %d' % n


def grammar2(r, d=0):
    def atom():
        k = r.random()
        if k < 0.35: return r.choice('ACGTacgtN')
        if k < 0.5: return r.choice(['.', '[ACG]', '[^T]', '[A-C]', '\\w', '\\d', '[[:alpha:]]', '[AC]', '\\s', '\\S', '[^A]'])
        if k < 0.55: return r.choice(['^', '$', '\\b', '\\B', '\\A', '\\z', '\\Z', '\\G'])
        if d < 3 and k < 0.85:
            inner = '|'.join(grammar2(r, d + 1) for _ in range(r.choice([1, 1, 2, 3])))
            return r.choice(['(%s)', '(?:%s)', '(?>%s)', '(?=%s)', '(?!%s)', '(?<=%s)', '(?<!%s)', '(?i:%s)', '(?<n>%s)']) % inner
        return r.choice('ACGT')
    out = ''
    for _ in range(r.randint(1, 5)):
        a = atom()
        if r.random() < 0.4: a += r.choice(['*', '+', '?', '{2}', '{1,3}', '{2,}', '*?', '+?', '??', '*+', '++', '?+', '{1,2}?', '{0,2}'])
        out += a
    return out


def grammar1(r):
    parts = []
    for _ in range(r.randint(1, 7)):
        a = r.choice(ATOMS)
        parts.append(a + (r.choice(QUANT) if r.random() < 0.35 else ''))
    p = ''.join(parts)
    if r.random() < 0.8:
        dd = p.count('(') - p.count(')')
        if dd > 0: p += ')' * dd
    return p


def main():
    out = sys.argv[1]
    if os.path.isabs(out) or '..' in out.split('/') or out.startswith('~') or '/' in out:
        sys.exit('OUT must be a file name in the current directory')
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 2500
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    r = random.Random(seed)
    pats = list(CURATED)
    while len(pats) < n:
        pats.append(grammar1(r) if len(pats) % 2 == 0 else grammar2(r))
    seen = set()
    rows = []
    dna = lambda: ''.join(r.choice('ACGT') for _ in range(r.randint(0, 14)))
    for p in pats:
        if p in seen: continue
        seen.add(p)
        subs = ['', 'aab', 'abcabc', 'a\nb', 'AbC'] if p in CURATED else r.sample(SUBJ, 2)
        subs += [dna(), dna()]
        if p in CURATED: subs += ['ACGTACGT', 'aaaaaaaaaaaaaaaaaaaa', 'a b\r\nc', '((a)(b))', 'ATGGCCATT']
        for s in subs:
            rows.append('%s\t%s\t%s' % (esc(p), esc(s), lib(p, s)))
    # the classes of B09 WP113b
    runs = lambda: ''.join(r.choice('abc') * r.choice([1, 1, 2, 4]) for _ in range(r.randint(0, 6)))
    high = lambda: ''.join(r.choice(['a', 'a', 'b', 'c', '\x80', '\x9f', '\xbf', '\xc0', '\x7f']) for _ in range(r.randint(1, 10)))
    for p in QUIRKS:
        if p in seen: continue
        seen.add(p)
        for s in ['', 'a', 'aaaa', 'abcabc', 'aab', 'ba', 'xAbzacd', 'a\x80a\x81b', 'b\x90\x90c', high(), runs()]:
            rows.append('%s\t%s\t%s' % (esc(p), esc(s), lib(p, s)))
    classes = 0
    while classes < n // 2:
        p = dfa_class(r)
        if p in seen: continue
        seen.add(p)
        classes += 1
        for s in [runs(), runs(), runs(), high() if classes % 3 == 0 else runs()]:
            rows.append('%s\t%s\t%s' % (esc(p), esc(s), lib(p, s)))
    with gzip.GzipFile(out, 'wb', mtime=0) as f:
        f.write(('\n'.join(rows) + '\n').encode('latin-1'))
    print(len(rows), 'rows')


if __name__ == '__main__':
    main()
