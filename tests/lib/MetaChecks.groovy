import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths
import java.util.zip.GZIPInputStream

/**
 * Output checks shared by tests/main.nf.test. Each method throws an AssertionError with a
 * readable message, so a failing nf-test says what was wrong.
 */
class MetaChecks {

    static List<String> lines(Path p) {
        def stream = p.toString().endsWith('.gz') ? new GZIPInputStream(Files.newInputStream(p)) : Files.newInputStream(p)
        return stream.withReader { it.readLines() }
    }

    /** Split one CSV/TSV line; double-quoted fields may hold the separator (singles annotation lists do). */
    static List<String> split(String line, String sep) {
        def out = []
        def cur = new StringBuilder()
        boolean quoted = false
        for (int i = 0; i < line.length(); i++) {
            def ch = line.charAt(i) as String
            if (ch == '"') {
                if (quoted && i + 1 < line.length() && line.charAt(i + 1) == '"' as char) { cur << '"'; i++ }
                else quoted = !quoted
            } else if (ch == sep && !quoted) { out << cur.toString(); cur = new StringBuilder() }
            else cur << ch
        }
        out << cur.toString()
        return out
    }

    /** Header + rows (as maps) of a CSV/TSV; separator guessed from the header. */
    static Map table(String path) {
        def p = Paths.get(path)
        assert Files.isRegularFile(p) : "missing ${path}"
        def ls = lines(p).findAll { it.trim() }
        assert ls : "${path} is empty"
        def sep = ls[0].contains('\t') ? '\t' : ','
        def header = split(ls[0], sep)
        def rows = ls.drop(1).collect { l ->
            def f = split(l, sep)
            assert f.size() == header.size() : "${path}: row has ${f.size()} fields, header ${header.size()}: ${l}"
            [header, f].transpose().collectEntries()
        }
        return [header: header, rows: rows]
    }

    /** Every non-NA value of the columns whose names match a regex is a p-value in [0, 1]. */
    static void checkPValues(Map t, String colRegex, String what) {
        def cols = t.header.findAll { it ==~ colRegex }
        assert cols : "${what}: no column matches ${colRegex}"
        t.rows.each { r ->
            cols.each { c ->
                def v = r[c]
                if (v && v != 'NA') {
                    def d = v as double
                    assert d >= 0 && d <= 1 : "${what}: ${c} = ${v} is not a p-value"
                }
            }
        }
    }

    static void requireColumns(Map t, List cols, String what) {
        def missing = cols - t.header
        assert !missing : "${what}: missing columns ${missing}"
    }

    /** Sorted identity strings of table rows, for snapshots that don't depend on float digits. */
    static List<String> ids(Map t, List cols) {
        t.rows.collect { r -> cols.collect { r[it] }.join(':') }.sort()
    }
}
