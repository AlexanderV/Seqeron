// B09 WP91 (F382): the oracle of the value parsers of Go's flag package that dash_client uses (flag.IntVar = strconv.ParseInt(s, 0, 64), flag.Float64Var = strconv.ParseFloat(s, 64), flag.BoolVar = strconv.ParseBool).
// Reads one JSON string per line from standard input, writes  <json>\t<int>\t<float>\t<bool>  where int = the value or "parse error" / "value out of range" (the text of the flag package: numError), float = the 16 hex digits of the IEEE bits or the error, bool = true / false / "parse error".
// Own code (standard library only); built and run by scripts/alignment/gen_go_flagvalue_oracle.py with the Go toolchain of the machine.
package main

import (
	"bufio"
	"encoding/json"
	"errors"
	"fmt"
	"math"
	"os"
	"strconv"
)

func numError(err error) string {
	var ne *strconv.NumError
	if errors.As(err, &ne) {
		if ne.Err == strconv.ErrSyntax {
			return "parse error"
		}
		if ne.Err == strconv.ErrRange {
			return "value out of range"
		}
	}
	return err.Error()
}

func main() {
	sc := bufio.NewScanner(os.Stdin)
	sc.Buffer(make([]byte, 1<<20), 1<<20)
	for sc.Scan() {
		var s string
		if err := json.Unmarshal(sc.Bytes(), &s); err != nil {
			panic(err)
		}
		iv, ie := strconv.ParseInt(s, 0, 64)
		is := strconv.FormatInt(iv, 10)
		if ie != nil {
			is = numError(ie) + ":" + strconv.FormatInt(iv, 10)
		}
		fv, fe := strconv.ParseFloat(s, 64)
		fs := fmt.Sprintf("%016x", math.Float64bits(fv))
		if fe != nil {
			fs = numError(fe) + ":" + fs
		}
		bv, be := strconv.ParseBool(s)
		bs := strconv.FormatBool(bv)
		if be != nil {
			bs = "parse error"
		}
		fmt.Printf("%s\t%s\t%s\t%s\n", sc.Text(), is, fs, bs)
	}
}
