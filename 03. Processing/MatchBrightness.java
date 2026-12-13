package org.mif.serial;

import ij.*;
import ij.gui.GenericDialog;
import ij.plugin.PlugIn;
import ij.plugin.filter.GaussianBlur;
import ij.process.ByteProcessor;
import java.nio.file.*;

public final class MatchBrightness implements PlugIn {
    public void run(String arg){
        try{
            ImagePlus im=WindowManager.getCurrentImage();SectionIO.check(im);
            if("matched".equals(im.getProp(SectionIO.STAGE)))throw new IllegalArgumentException("Select the registered source at acquired brightness.");
            GenericDialog d=new GenericDialog("Match registered sections");
            d.addStringField("Planes per section in cut order",SectionIO.defaultLengths(im),45);
            int nc=im.getNChannels();String[] labels=new String[nc];boolean[] selected=new boolean[nc];
            for(int c=0;c<nc;c++){labels[c]="Channel "+(c+1);selected[c]=true;}
            d.addCheckboxGroup((nc+1)/2,2,labels,selected);d.addCheckbox("Gaussian blur on selected channels",false);
            d.addNumericField("Gaussian sigma (XY pixels)",1,2);d.showDialog();if(d.wasCanceled())return;
            int[] lengths=SectionIO.lengths(d.getNextString(),im.getNSlices());
            for(int c=0;c<nc;c++)selected[c]=d.getNextBoolean();
            boolean blur=d.getNextBoolean();double sigma=d.getNextNumber();
            Path target=SectionIO.destination("brightness_matched");if(target==null)return;
            if(!im.lockSilently())throw new IllegalStateException("The selected stack is busy.");
            try{process(im,lengths,selected,blur?sigma:0,blur,target);}finally{im.unlock();}
            SectionIO.openOutput(target.toString()).show();
        }catch(Exception e){IJ.handleException(e);}
    }
    public static void process(ImagePlus im,int[] lengths,boolean[] selected,double sigma,boolean blur,Path target)throws Exception{
        SectionIO.check(im);
        if("matched".equals(im.getProp(SectionIO.STAGE)))throw new IllegalArgumentException("This input is already brightness matched.");
        if(selected.length!=im.getNChannels())throw new IllegalArgumentException("Channel count mismatch.");
        boolean any=false;for(boolean c:selected)any|=c;
        if(!any)throw new IllegalArgumentException("Choose one or more channels to match.");
        if(blur && (!Double.isFinite(sigma)||sigma<=0))throw new IllegalArgumentException("Select a positive Gaussian sigma.");
        SectionIO.write(im,im.getWidth(),im.getHeight(),lengths,"matched",target,new SectionIO.Planes(){
            byte[][][] channelLuts;int firstZ;
            final GaussianBlur filter=new GaussianBlur();
            public void start(int section,int first,int end){
                firstZ=first;channelLuts=new byte[selected.length][][];
                for(int c=0;c<selected.length;c++)if(selected[c]){
                    long[] sums=new long[end-first+1];long peak=0;
                    for(int z=first;z<=end;z++){
                        long sum=0;for(byte b:SectionIO.pixels(im,c+1,z))sum+=b&255;
                        sums[z-first]=sum;peak=Math.max(peak,sum);
                    }
                    byte[][] lut=new byte[sums.length][];
                    for(int k=0;k<sums.length;k++)if(sums[k]>0 && sums[k]!=peak){
                        double gain=(double)peak/sums[k];lut[k]=new byte[256];
                        for(int v=0;v<256;v++)lut[k][v]=(byte)Math.min(255,(int)Math.floor(v*gain+.5));
                    }
                    channelLuts[c]=lut;
                }
            }
            public byte[] plane(int c,int z){
                byte[] raw=SectionIO.pixels(im,c,z);if(!selected[c-1])return raw;
                byte[] lut=channelLuts[c-1][z-firstZ],out=raw;
                if(lut!=null){
                    out=new byte[raw.length];
                    for(int i=0;i<raw.length;i++)out[i]=lut[raw[i]&255];
                }
                if(blur){
                    if(out==raw)out=raw.clone();
                    filter.blurGaussian(new ByteProcessor(im.getWidth(),im.getHeight(),out),sigma);
                }
                return out;
            }
        });
    }
}
