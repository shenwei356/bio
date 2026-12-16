// Package linewrap writes sequence and quality fields without copying whole records.
package linewrap

import "io"

// Field carries the output column across input chunks. Start a new Field for
// each sequence or quality string. The caller writes the final newline.
type Field struct {
	Width  int // nonpositive disables wrapping
	column int
}

var newline = []byte{'\n'}

// Write checks short writes even for destinations without buffering.
func Write(w io.Writer, p []byte) error {
	n, err := w.Write(p)
	if n != len(p) && err == nil {
		return io.ErrShortWrite
	}
	return err
}

// Append inserts a newline only when another character follows a full line.
func (f *Field) Append(w io.Writer, p []byte) error {
	if f.Width <= 0 {
		return Write(w, p)
	}
	for len(p) > 0 {
		if f.column == f.Width {
			if err := Write(w, newline); err != nil {
				return err
			}
			f.column = 0
		}
		n := min(f.Width-f.column, len(p))
		if err := Write(w, p[:n]); err != nil {
			return err
		}
		f.column += n
		p = p[n:]
	}
	return nil
}
