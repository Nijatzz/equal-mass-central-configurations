import java.io.*; import java.util.*;

/** Pieces of a ledger computed again under other settings of the Java machine (plain.sh: without vector instructions, or with array checks).
 *  Plain save n depth file id,id,...     writes the boxes of these pieces        Plain work n file     prints their ledger lines */
public class Plain {
    public static void main(String[] a) throws Exception {
        Cci.settings(); Cci.init(Integer.parseInt(a[1])); Cci.seq = Cci.sequences();
        if (a[0].equals("save")) {
            Cci.makePieces(Integer.parseInt(a[2]));
            try (DataOutputStream o = new DataOutputStream(new FileOutputStream(a[3]))) { for (String s : a[4].split(",")) { int id = Integer.parseInt(s); Cci.Piece p = Cci.pieces.get(id); o.writeInt(id); o.writeInt(p.start); for (float x : p.lo) o.writeFloat(x); for (float x : p.hi) o.writeFloat(x); } }
            return;
        }
        Cci.Tree w = new Cci.Tree(); Cci.pieces = new ArrayList<>();
        try (DataInputStream in = new DataInputStream(new BufferedInputStream(new FileInputStream(a[2])))) {
            while (in.available() > 0) {
                int id = in.readInt(); Cci.Piece p = new Cci.Piece(); p.start = in.readInt(); p.lo = new float[Cci.N]; p.hi = new float[Cci.N]; for (int v = 0; v < Cci.N; v++) p.lo[v] = in.readFloat(); for (int v = 0; v < Cci.N; v++) p.hi[v] = in.readFloat();
                while (Cci.pieces.size() <= id) Cci.pieces.add(null); Cci.pieces.set(id, p); System.out.println(Cci.work(w, id));
            }
        }
    }
}
