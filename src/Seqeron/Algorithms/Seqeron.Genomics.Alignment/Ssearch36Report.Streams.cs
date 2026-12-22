using System.Text;

namespace Seqeron.Genomics.Alignment;

// The output files of the program are C streams: a file opened twice by the program (two -m F entries with one name, -O with a second -m F of the same name) has two FILE structures with a buffer of 4096 bytes and an own file offset each,
// opened with truncation, so the bytes of the two streams overwrite each other at the moment the buffers are written (glibc: when a buffer fills up and at fflush / fclose). B09 WP114o, row R15-14f: the order of the opens, the
// flushes of comp_lib9.c / compacc2e.c / mshowbest.c / mshowalign2.c / url_subs.c and the closes is recorded while the report is written, and the file is assembled from the records.
internal sealed partial class ReportRun
{
    private const int StdioBlock = 4096;

    private sealed class FileStream(string name, StringBuilder text)
    {
        public string Name { get; } = name;

        public StringBuilder Text { get; } = text;

        public bool Opened { get; set; }
    }

    private enum StreamEvent
    {
        Open,
        Settle,
        Flush,
        Close,
    }

    private readonly List<(FileStream Stream, StreamEvent Kind, int Length)> _streamLog = [];
    private readonly Dictionary<StringBuilder, FileStream> _streamOf = new(ReferenceEqualityComparer.Instance);
    private readonly Dictionary<string, List<FileStream>> _streamsOfName = new(StringComparer.Ordinal);

    private StringBuilder _curStream = new();

    // the stream the report writes to; a change of the stream settles the buffer of the stream left (the full blocks it holds are written before the next stream writes)
    private StringBuilder _cur
    {
        get => _curStream;
        set
        {
            if (!ReferenceEquals(_curStream, value) && _streamOf.TryGetValue(_curStream, out var left))
                _streamLog.Add((left, StreamEvent.Settle, _curStream.Length));
            _curStream = value;
        }
    }

    private FileStream NewFileStream(string name)
    {
        var fs = new FileStream(name, new StringBuilder());
        _streamOf[fs.Text] = fs;
        if (!_streamsOfName.TryGetValue(name, out var list))
            _streamsOfName[name] = list = [];
        list.Add(fs);
        return fs;
    }

    // fopen(name, "w"): the file is created or truncated now
    private void OpenFileStream(FileStream fs)
    {
        if (fs.Opened)
            return;
        fs.Opened = true;
        _streamLog.Add((fs, StreamEvent.Open, 0));
    }

    // fflush of the stream of the report (no effect on stdout)
    private void Flush()
    {
        if (_streamOf.TryGetValue(_curStream, out var fs))
            _streamLog.Add((fs, StreamEvent.Flush, _curStream.Length));
    }

    // fflush and fclose
    private void CloseFileStream(FileStream fs) => _streamLog.Add((fs, StreamEvent.Close, fs.Text.Length));

    // the content of the files: a file of one stream is the text of the stream, a file named by several streams is what the writes of the buffers leave
    private Dictionary<string, string> AssembleFiles()
    {
        var files = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var (name, streams) in _streamsOfName)
        {
            if (streams.Count == 1)
            {
                files[name] = streams[0].Text.ToString();
                continue;
            }

            var image = new List<char>();
            var written = streams.ToDictionary(s => s, _ => 0);       // the offset of the file of every stream: the bytes it has written
            var accounted = streams.ToDictionary(s => s, _ => 0);     // the bytes of the stream that are in its buffer or written
            var pending = streams.ToDictionary(s => s, _ => 0);       // the bytes in the buffer
            void Write(FileStream s, int count)
            {
                int at = written[s];
                string text = s.Text.ToString(at, count);
                while (image.Count < at)
                    image.Add('\0');
                for (int i = 0; i < count; i++)
                {
                    if (at + i < image.Count)
                        image[at + i] = text[i];
                    else
                        image.Add(text[i]);
                }

                written[s] = at + count;
                pending[s] -= count;
            }

            void Settle(FileStream s, int length)
            {
                int d = length - accounted[s];
                if (d <= 0)
                    return;
                accounted[s] = length;
                int total = pending[s] + d;
                if (total <= StdioBlock)
                {
                    pending[s] = total;
                    return;
                }

                // the buffer is full: it is written, the blocks of a long text are written directly, the rest stays in the buffer (a text that fills the buffer exactly stays in it)
                int blocks = total / StdioBlock;
                if (total % StdioBlock == 0)
                    blocks--;

                pending[s] = total;
                Write(s, blocks * StdioBlock);
            }

            foreach (var (s, kind, length) in _streamLog)
            {
                if (!written.ContainsKey(s))
                    continue;
                switch (kind)
                {
                    case StreamEvent.Open:
                        image.Clear();
                        break;
                    case StreamEvent.Settle:
                        Settle(s, length);
                        break;
                    default:
                        Settle(s, length);
                        Write(s, pending[s]);
                        break;
                }
            }

            files[name] = new string([.. image]);
        }

        return files;
    }
}
