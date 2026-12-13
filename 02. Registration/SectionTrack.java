package org.mif.serial;

import ij.ImagePlus;
import java.awt.geom.Point2D;
import java.util.HashMap;
import java.util.Map;
import java.util.TreeMap;

/** Manual marks at known depths. Predictions are disposable and never become fitted points by themselves. */
final class SectionTrack {
    final TreeMap<Integer,Point2D.Double> marks = new TreeMap<>();
    private final Map<Long,Estimate> cache = new HashMap<>();
    static final int PATCH=10, SEARCH=6;
    static final class Estimate {
        final Point2D.Double xy;
        final int reached;
        final boolean manual;
        Estimate(Point2D.Double p,int z,boolean m){xy=p;reached=z;manual=m;}
    }
    SectionTrack copy(){
        SectionTrack t=new SectionTrack();
        for(Map.Entry<Integer,Point2D.Double> e:marks.entrySet())t.marks.put(e.getKey(),(Point2D.Double)e.getValue().clone());
        return t;
    }
    void put(int z,Point2D.Double p){marks.put(z,(Point2D.Double)p.clone());cache.clear();}
    void clear(){marks.clear();cache.clear();}
    boolean empty(){return marks.isEmpty();}
    static int global(int[] ends,int join,int side,int depth){
        return side==0?ends[join]-depth+1:ends[join]+depth;
    }
    static byte[] pixels(ImagePlus im,int channel,int z){
        return (byte[])im.getStack().getPixels(im.getStackIndex(channel,z,1));
    }
    Estimate at(ImagePlus im,int[] ends,int channel,int join,int side,int target){
        if(marks.isEmpty())return null;
        if(marks.containsKey(target))return new Estimate(marks.get(target),target,true);
        Integer lo=marks.floorKey(target),hi=marks.ceilingKey(target);
        int origin=lo==null?hi:hi==null?lo:target-lo<=hi-target?lo:hi;
        int dir=target>origin?1:-1;
        Estimate current=new Estimate(marks.get(origin),origin,true);
        for(int z=origin+dir;z!=target+dir;z+=dir){
            long key=((long)origin<<32)|(z&0xffffffffL);
            Estimate next=cache.get(key);
            if(next==null){
                byte[] a=pixels(im,channel,global(ends,join,side,z-dir)),b=pixels(im,channel,global(ends,join,side,z));
                Point2D.Double p=step(a,b,current.xy,im.getWidth(),im.getHeight());
                next=p==null?new Estimate(current.xy,z-dir,false):new Estimate(p,z,false);
                cache.put(key,next);
            }
            if(next.reached!=z)return next;
            current=next;
        }
        return current;
    }
    private static double sample(byte[] a,int x,int y,int w){
        int i=y*w+x;
        return ((a[i]&255)+(a[i+1]&255)+(a[i+w]&255)+(a[i+w+1]&255))*.25;
    }
    private static Point2D.Double best(byte[] a,byte[] b,Point2D.Double p,int w,int h){
        int x=(int)Math.round(p.x),y=(int)Math.round(p.y),border=PATCH+SEARCH+2;
        if(x<border || y<border || x>=w-border || y>=h-border)return null;
        double[] tpl=new double[121];int n=0;double sum=0,power=0;
        for(int j=-PATCH;j<=PATCH;j+=2)for(int i=-PATCH;i<=PATCH;i+=2){
            double v=sample(a,x+i,y+j,w);tpl[n++]=v;sum+=v;power+=v*v;
        }
        double var=power-sum*sum/n;
        if(var<n*.8*.8)return null;
        double[][] score=new double[2*SEARCH+1][2*SEARCH+1];
        int bestX=0,bestY=0;double high=-2,runner=-2;
        for(int dy=-SEARCH;dy<=SEARCH;dy++)for(int dx=-SEARCH;dx<=SEARCH;dx++){
            double u=0,vv=0,uv=0;int k=0;
            for(int j=-PATCH;j<=PATCH;j+=2)for(int i=-PATCH;i<=PATCH;i+=2){
                double v=sample(b,x+i+dx,y+j+dy,w);u+=v;vv+=v*v;uv+=tpl[k++]*v;
            }
            double den=vv-u*u/n;
            double c=den<n*.8*.8?-2:(uv-sum*u/n)/Math.sqrt(var*den);
            score[dy+SEARCH][dx+SEARCH]=c;
            if(c>high){high=c;bestX=dx;bestY=dy;}
        }
        if(high<.65 || Math.abs(bestX)==SEARCH || Math.abs(bestY)==SEARCH)return null;
        for(int j=-SEARCH;j<=SEARCH;j++)for(int i=-SEARCH;i<=SEARCH;i++)
            if((i-bestX)*(i-bestX)+(j-bestY)*(j-bestY)>=16)
                runner=Math.max(runner,score[j+SEARCH][i+SEARCH]);
        if(high-runner<.035)return null;
        return new Point2D.Double(p.x+bestX,p.y+bestY);
    }
    static Point2D.Double step(byte[] a,byte[] b,Point2D.Double p,int w,int h){
        Point2D.Double q=best(a,b,p,w,h);if(q==null)return null;
        Point2D.Double back=best(b,a,q,w,h);
        return back!=null && p.distance(back)<=1.5?q:null;
    }
}
