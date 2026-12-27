import java.math.*; import java.util.*;
/** Skeptic: for every shape: in how many cells it is found, and in how many of them all handover boxes are lost if the boxes holding this shape are lost.  Scan cells solutions */
public final class Scan {
  public static void main(String[] a) throws Exception {
    List<float[]> cs = FC.read(a[0]); List<String> names = new ArrayList<>(); List<BigDecimal[][]> W = BoxAttack.read(a[1], names); Map<Integer,List<BoxAttack.Lab>> L = new TreeMap<>(); for (int k = 0; k < W.size(); k++) BoxAttack.forms(W.get(k), names.get(k), L.computeIfAbsent(Integer.parseInt(names.get(k).split(" ")[1]), x -> new ArrayList<>()));
    FC f = new FC(); int withHand = 0; Map<Integer,int[]> R = new TreeMap<>(); for (int s : L.keySet()) R.put(s, new int[3]);
    for (float[] c : cs) { List<float[]> h = new ArrayList<>(); f.cell(c, h); if (h.isEmpty()) continue; withHand++; for (int s : L.keySet()) { int n = 0; for (float[] b : h) { boolean hit = false; for (BoxAttack.Lab l : L.get(s)) { boolean in = true; for (int v = 0; v < FC.NC; v++) if (b[v] > l.t[v]+1e-5 || b[FC.NC+v] < l.t[v]-1e-5) in = false; hit |= in; } if (hit) n++; } if (n > 0) { int[] r = R.get(s); r[0]++; r[1] += n; if (n == h.size()) r[2]++; } } }
    System.out.println("cells "+cs.size()+", with a handover "+withHand); for (int s : R.keySet()) System.out.println("shape "+s+": in "+R.get(s)[0]+" cells ("+R.get(s)[1]+" boxes), of which "+R.get(s)[2]+" cells would report nothing");
  }
}
