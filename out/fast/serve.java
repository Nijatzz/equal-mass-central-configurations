    /** all pieces for the GPU program: a text line (header), then for each piece start number of its strip sequence, first body of the last strip, bits "same strip as the body before", box (little endian) */
    static void dump(int depth, String file) throws Exception {
        String head = header(depth); makePieces(depth); java.nio.ByteBuffer b = java.nio.ByteBuffer.allocate(pieces.size() * (12 + 8 * N)).order(java.nio.ByteOrder.LITTLE_ENDIAN);
        for (Piece p : pieces) { int[] s = seq.get(p.start); boolean[] e = sameStrip(s); int m = 0; for (int i = 0; i < n; i++) if (e[i]) m |= 1 << i; b.putInt(p.start); b.putInt(firstOfLast(s)); b.putInt(m); for (float x : p.lo) b.putFloat(x); for (float x : p.hi) b.putFloat(x); }
        try (FileOutputStream o = new FileOutputStream(file)) { o.write((head + "\nM=" + Float.floatToRawIntBits(M) + " above=" + above + "\n").getBytes(StandardCharsets.US_ASCII)); o.write(b.array()); }
        System.out.print(pieces.size() + " pieces, " + above + " boxes above them, Rlo " + Rlo + " Rhi " + Rhi + " M " + M + "\n"); System.out.flush();
    }
    /** the end of the search for the GPU program: standard input = for each finished piece five ints (number, boxes, discarded by first stage, by the test, small boxes) and the small boxes (lo, hi); output = its line of the ledger */
    static void serve(int depth, String file, int threads) throws Exception {
        dump(depth, file); DataInputStream in = new DataInputStream(new BufferedInputStream(System.in, 1 << 16)); java.util.concurrent.ExecutorService pool = java.util.concurrent.Executors.newFixedThreadPool(threads); ThreadLocal<Tree2> tree = ThreadLocal.withInitial(Tree2::new);
        while (true) {
            byte[] h = new byte[20]; try { in.readFully(h); } catch (EOFException e) { break; }
            java.nio.ByteBuffer b = java.nio.ByteBuffer.wrap(h).order(java.nio.ByteOrder.LITTLE_ENDIAN); int id = b.getInt(), boxes = b.getInt(), first = b.getInt(), test = b.getInt(), small = b.getInt(); byte[] d = new byte[small * 8 * N]; in.readFully(d);
            java.nio.FloatBuffer f = java.nio.ByteBuffer.wrap(d).order(java.nio.ByteOrder.LITTLE_ENDIAN).asFloatBuffer(); float[][] box = new float[small][2 * N]; for (float[] x : box) f.get(x);
            pool.execute(() -> { Tree2 w = tree.get(); w.boxes = boxes; w.exclA = first; w.exclB = test; w.hand = small; w.fin.sol.clear(); w.fin.undecided.clear(); w.ends.clear(); w.ends.addAll(Arrays.asList(box)); w.finishAll(); String s = line(w, id, pieces.get(id), 0, 0, 0, 0) + "\n"; synchronized (tree) { System.out.print(s); System.out.flush(); } });
        }
        pool.shutdown(); pool.awaitTermination(9, java.util.concurrent.TimeUnit.DAYS);
    }
