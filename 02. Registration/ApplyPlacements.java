package org.mif.serial;

import ij.*;
import ij.gui.GenericDialog;
import ij.io.OpenDialog;
import ij.plugin.PlugIn;
import java.awt.geom.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

public final class ApplyPlacements implements PlugIn {
    public static final String CANVAS="source_width\tsource_height\tcanvas_width\tcanvas_height";
    public static final String MATRICES="section\tplanes\ta\tb\ttx\tc\td\tty";
    public static final class Layout {public int w,h;public int[] lengths;public double[][] maps;}
    public void run(String arg){
        try{
            ImagePlus im=WindowManager.getCurrentImage();SectionIO.check(im);
            String path=new OpenDialog("Select the chosen placements TSV",null).getPath();if(path==null)return;
            List<String> rows=Files.readAllLines(Paths.get(path),StandardCharsets.UTF_8);
            String lengths=SectionIO.defaultLengths(im);
            if(rows.isEmpty())throw new IllegalArgumentException("Empty placement file.");
            if(!rows.get(0).equals(CANVAS)){
                GenericDialog d=new GenericDialog("Apply selected joins");d.addStringField("Planes per section in cut order",lengths,45);
                d.showDialog();if(d.wasCanceled())return;lengths=d.getNextString();
            }
            Layout layout=parse(rows,im,lengths);
            Path target=SectionIO.destination("registered_acquired");if(target==null)return;
            if(!im.lockSilently())throw new IllegalStateException("The selected stack is busy.");
            try{apply(im,layout,target);}finally{im.unlock();}
            SectionIO.openOutput(target.toString()).show();
        }catch(Exception e){IJ.handleException(e);}
    }
    static double number(String text){double v=Double.parseDouble(text);if(!Double.isFinite(v))throw new IllegalArgumentException("Non-finite placement coefficient.");return v;}
    static int positive(String token){int n=Integer.parseInt(token);if(n<1)throw new IllegalArgumentException("Expected a positive integer.");return n;}
    public static Layout parse(List<String> rows,ImagePlus im,String inputLengths)throws Exception{
        if(rows.isEmpty())throw new IllegalArgumentException("Empty placement file.");
        Layout l=new Layout();String header=rows.get(0).replace("\uFEFF","");
        if(header.equals(CANVAS)){
            if(rows.size()<4 || !MATRICES.equals(rows.get(2)))throw new IllegalArgumentException("Invalid canvas or matrix table header.");
            String[] g=rows.get(1).split("\t",-1);
            if(g.length!=4||positive(g[0])!=im.getWidth()||positive(g[1])!=im.getHeight())throw new IllegalArgumentException("The source dimensions differ from the placement table.");
            l.w=positive(g[2]);l.h=positive(g[3]);Math.multiplyExact(l.w,l.h);
            l.lengths=new int[rows.size()-3];l.maps=new double[l.lengths.length][6];
            for(int s=0;s<l.lengths.length;s++){
                String[] r=rows.get(s+3).split("\t",-1);
                if(r.length!=8||positive(r[0])!=s+1)throw new IllegalArgumentException("Expected one matrix per section in cut order.");
                l.lengths[s]=positive(r[1]);for(int i=0;i<6;i++)l.maps[s][i]=number(r[i+2]);
                double[] m=l.maps[s];if(Math.abs(m[0]*m[4]-m[1]*m[3])<1e-12)throw new IllegalArgumentException("Singular section transform.");
            }
            SectionIO.lengths(SectionIO.lengthsText(l.lengths),im.getNSlices());
            if(!inputLengths.trim().isEmpty()&&!Arrays.equals(l.lengths,SectionIO.lengths(inputLengths,im.getNSlices())))throw new IllegalArgumentException("Section boundaries differ from the opened stack.");
            return l;
        }
        boolean microns=header.startsWith("Join\tClockwise degrees\tX (um)\tY (um)\tBasis");
        if(!microns && !header.startsWith("Join\tClockwise degrees\tX (px)\tY (px)\tBasis"))throw new IllegalArgumentException("Unrecognized placement table. See README for the two supported formats.");
        double scale=SectionIO.shiftScale(im);
        if(microns&&SectionIO.umFactor(im.getCalibration())==0)throw new IllegalArgumentException("The table is in micrometres. Calibrate the source XY pixels before applying it.");
        if(!microns)scale=1;
        l.lengths=SectionIO.lengths(inputLengths,im.getNSlices());
        if(rows.size()!=l.lengths.length)throw new IllegalArgumentException("Provide one placement row per adjacent join.");
        int w=im.getWidth(),h=im.getHeight();double midX=(w-1)*.5,midY=(h-1)*.5;
        AffineTransform[] poses=new AffineTransform[l.lengths.length];poses[0]=new AffineTransform();
        double minX=0,minY=0,maxX=w-1,maxY=h-1;
        for(int s=1;s<poses.length;s++){
            String[] r=rows.get(s).split("\t",-1);
            if(r.length<5||!r[0].equals(String.format(Locale.ROOT,"%03d-%03d",s,s+1)))throw new IllegalArgumentException("Unexpected join at row "+(s+1));
            AffineTransform local=AffineTransform.getTranslateInstance(number(r[2])/scale,number(r[3])/scale);
            local.rotate(Math.toRadians(number(r[1])),midX,midY);
            poses[s]=new AffineTransform(poses[s-1]);poses[s].concatenate(local);
            double[] corners={0,0,w-1,0,0,h-1,w-1,h-1};poses[s].transform(corners,0,corners,0,4);
            for(int k=0;k<8;k+=2){minX=Math.min(minX,corners[k]);minY=Math.min(minY,corners[k+1]);maxX=Math.max(maxX,corners[k]);maxY=Math.max(maxY,corners[k+1]);}
        }
        double x0=Math.floor(minX),y0=Math.floor(minY);
        l.w=Math.toIntExact((long)(Math.ceil(maxX)-x0+1));l.h=Math.toIntExact((long)(Math.ceil(maxY)-y0+1));
        Math.multiplyExact(l.w,l.h);l.maps=new double[poses.length][6];
        for(int s=0;s<poses.length;s++){
            AffineTransform inv=poses[s].createInverse();inv.translate(x0,y0);
            l.maps[s]=new double[]{inv.getScaleX(),inv.getShearX(),inv.getTranslateX(),inv.getShearY(),inv.getScaleY(),inv.getTranslateY()};
        }
        return l;
    }
    public static void apply(ImagePlus im,Layout layout,Path target)throws Exception{
        String stage=im.getProp(SectionIO.STAGE);
        if("registered".equals(stage)||"matched".equals(stage))throw new IllegalArgumentException("Apply the placements to the original assembled stack.");
        SectionIO.write(im,layout.w,layout.h,layout.lengths,"registered",target,new SectionIO.Planes(){
            Warp warp;
            public void start(int s,int first,int end){warp=new Warp(im.getWidth(),im.getHeight(),layout.w,layout.h,layout.maps[s]);}
            public byte[] plane(int c,int z){return warp.apply(SectionIO.pixels(im,c,z));}
        });
    }
    private static strictfp final class Warp {
        final int sourceWidth,sourceHeight,stride;
        final int[] index;
        final double[] top,left;
        final byte[] padded;
        Warp(int sourceWidth,int sourceHeight,int width,int height,double[] m) {
            this.sourceWidth=sourceWidth;this.sourceHeight=sourceHeight;stride=sourceWidth+2;
            index=new int[Math.multiplyExact(width,height)];top=new double[index.length];left=new double[index.length];
            padded=new byte[Math.multiplyExact(stride,sourceHeight+2)];
            Arrays.fill(index,-1);
            for (int y=0; y<height; y++) {
                for (int x=0; x<width; x++) {
                    // Evaluate in the Y,X axis order of the audited scipy.ndimage fit.
                    double sy = m[4]*y + m[3]*x + m[5];
                    double sx = m[1]*y + m[0]*x + m[2];
                    if (sx <= -1 || sy <= -1 || sx >= sourceWidth || sy >= sourceHeight) continue;
                    int ix=(int)Math.floor(sx), iy=(int)Math.floor(sy);
                    int dst=y*width+x;
                    index[dst]=(iy+1)*stride+ix+1;
                    left[dst]=1.0-(sx-ix);
                    top[dst]=1.0-(sy-iy);
                }
            }
        }

        byte[] apply(byte[] src) {
            for (int y=0; y<sourceHeight; y++) System.arraycopy(src,y*sourceWidth,padded,(y+1)*stride+1,sourceWidth);
            byte[] dst=new byte[index.length];
            for (int i=0; i<dst.length; i++) {
                int j=index[i];
                if (j<0) continue;
                double t=top[i], l=left[i], b=1.0-t, r=1.0-l;
                double value=(padded[j]&255)*t*l;
                value+=(padded[j+1]&255)*t*r;
                value+=(padded[j+stride]&255)*b*l;
                value+=(padded[j+stride+1]&255)*b*r;
                dst[i]=(byte)(int)(value+0.5);
            }
            return dst;
        }
    }

}
