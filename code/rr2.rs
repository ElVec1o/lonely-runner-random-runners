// rr2.rs -- independent exact checks (integer and rational arithmetic), second referee pass, 2026-12-24. Rust only.
// usage: rr2 lam | cnt3 N.. | cnt4 N.. | mlfull n N delta_p delta_q | tri N | controls | n2sum
use std::env;
fn gcd(a:i128,b:i128)->i128{ if b==0 {a.abs()} else {gcd(b,a%b)} }
#[derive(Clone,Copy,Debug)] struct Q{n:i128,d:i128}
fn q(n:i128,d:i128)->Q{ let g=gcd(n,d).max(1); let s=if d<0{-1}else{1}; Q{n:s*n/g,d:s*d/g} }
fn qadd(a:Q,b:Q)->Q{ q(a.n*b.d+b.n*a.d,a.d*b.d) }
fn qf(a:Q)->f64{ a.n as f64/a.d as f64 }
// exact ML as fraction (num,den); candidates t=k/D, D=vi+vj, k=0..D/2 (symmetry t->1-t)
fn ml(v:&[i64])->(i64,i64){
    let n=v.len(); let mut bn:i64=0; let mut bd:i64=1;
    for i in 0..n { for j in i+1..n {
        let d=v[i]+v[j];
        for k in 1..=(d/2) {
            // value min_i ||k v_i / d|| = min(r,d-r)/d
            let mut m=d; // upper bound
            let mut ok=true;
            for &x in v { let r=(k*x)%d; let w= if r<d-r {r} else {d-r};
                if w<m {m=w;}
                // early break: m/d <= bn/bd
                if (m as i128)*(bd as i128) <= (bn as i128)*(d as i128) {ok=false;break;} }
            if ok { bn=m; bd=d; }
        }
    }}
    (bn,bd)
}
fn lt(f:(i64,i64),p:i64,qq:i64)->bool{ (f.0 as i128)*(qq as i128) < (p as i128)*(f.1 as i128) }
fn ks(n:usize,ls:&[i64])->Vec<Vec<i64>>{ // primitive k, mixed sign, >=2 nonzero, sum|k| in ls, one rep per +-
    let mut out=vec![]; let m=*ls.iter().max().unwrap();
    let mut k=vec![-m;n];
    loop {
        let l:i64=k.iter().map(|x|x.abs()).sum();
        if ls.contains(&l) {
            let nz=k.iter().filter(|&&x|x!=0).count();
            let g=k.iter().fold(0i128,|a,&x|gcd(a,x as i128));
            let first=k.iter().find(|&&x|x!=0).copied().unwrap_or(0);
            let pos=k.iter().any(|&x|x>0); let neg=k.iter().any(|&x|x<0);
            if nz>=2 && g==1 && first>0 && pos && neg { out.push(k.clone()); }
        }
        let mut i=0; loop { if i==n {return out;} k[i]+=1; if k[i]>m {k[i]=-m; i+=1;} else {break;} }
    }
}
fn count_k(k:&[i64],m:i64)->i128{ // #x in [0,m]^n with k.x=0
    let n=k.len(); let mut c:i128=0;
    // choose a pivot coordinate with k!=0 as last
    let piv=(0..n).rev().find(|&i|k[i]!=0).unwrap();
    let others:Vec<usize>=(0..n).filter(|&i|i!=piv).collect();
    let mut x=vec![0i64;n-1];
    loop {
        let s:i64=others.iter().zip(x.iter()).map(|(&i,&xi)|k[i]*xi).sum();
        if (-s)%k[piv]==0 { let y=-s/k[piv]; if y>=0&&y<=m {c+=1;} }
        let mut i=0; loop { if i==n-1 {return c;} x[i]+=1; if x[i]>m {x[i]=0;i+=1;} else {break;} }
    }
}
fn density(k:&[i64],m:i64)->Q{ // leading Ehrhart coeff of count_k(M j), degree n-1, with consistency check
    let n=k.len(); let d=n-1;
    let vals:Vec<i128>=(0..=n).map(|j| if j==0 {1} else {count_k(k,m*j as i64)}).collect();
    // finite differences of order d at 0.., order d+1 must vanish
    let diff=|ord:usize,s:usize|->i128{ let mut t:Vec<i128>=vals[s..=s+ord].to_vec(); for _ in 0..ord { for i in 0..t.len()-1 { t[i]=t[i+1]-t[i]; } t.pop(); } t[0] };
    assert!(diff(d+1,0)==0,"Ehrhart period assumption fails for {:?}",k);
    let mut f:i128=1; for i in 1..=d as i128 {f*=i;}
    q(diff(d,0), f*(m as i128).pow(d as u32))
}
fn main(){
    let a:Vec<String>=env::args().collect();
    match a[1].as_str() {
    "lam"=>{ // Lambda_1(n, delta) by Ehrhart densities: args n Lmax(odd, sum over |k|_1 odd 3..=Lmax) M
        let n:usize=a[2].parse().unwrap(); let lmax:i64=a[3].parse().unwrap(); let m:i64=a[4].parse().unwrap();
        let mut tot=q(0,1); let mut l=3;
        while l<=lmax { let kl=ks(n,&[l]); let mut sub=q(0,1);
            for k in &kl { sub=qadd(sub,density(k,m)); }
            tot=qadd(tot,sub); println!("n={} L={} #k={} contrib={}/{} cum={}/{} = {:.6}",n,l,kl.len(),sub.n,sub.d,tot.n,tot.d,qf(tot)); l+=2; }
    }
    "n2sum"=>{ // n=2 Lambda_1(2,0.49): sum over k mod +-, |k|_1 odd <50 of count-based density: x*a=y*b -> 1/max
        let mut s=q(0,1); // k=(a,-b), a,b>=1, gcd 1, a+b odd, 3<=a+b<=49 ; k and -k same; (a,-b) and (-a,b) same -> take as ordered (a,b) pairs
        for a in 1..=48i128 { for b in 1..=48i128 { if a+b<=49 && (a+b)%2==1 && a+b>=3 && gcd(a,b)==1 { s=qadd(s,q(1,a.max(b))); } } }
        println!("Lambda_1(2,0.49) = {}/{} = {:.6}",s.n,s.d,qf(s));
    }
    "cnt"=>{ // cnt n Lset N...   : #n-subsets of [N] having relation with |k|_1 in Lset ; prints N*P
        let n:usize=a[2].parse().unwrap(); let ls:Vec<i64>=a[3].split(',').map(|x|x.parse().unwrap()).collect();
        let kl=ks(n,&ls); println!("n={} L={:?} #k={}",n,ls,kl.len());
        for s in &a[4..] { let nn:i64=s.parse().unwrap(); let mut c:u64=0;
            let mut v=vec![0i64;n];
            // recursive enumeration of increasing n-tuples
            fn rec(pos:usize,start:i64,nn:i64,v:&mut Vec<i64>,kl:&Vec<Vec<i64>>,c:&mut u64){ let n=v.len();
                if pos==n { for k in kl { let mut s=0i64; for i in 0..n {s+=k[i]*v[i];} if s==0 {*c+=1;return;} } return; }
                for x in start..=nn-(n-pos-1) as i64 { v[pos]=x; rec(pos+1,x+1,nn,v,kl,c); } }
            rec(0,1,nn,&mut v,&kl,&mut c);
            let mut tot:f64=1.0; for i in 0..n { tot*=(nn-i as i64) as f64/(i+1) as f64; }
            println!("N={} count={} N*P={:.5} (N^2*P={:.4})",nn,c,nn as f64*c as f64/tot,(nn*nn) as f64*c as f64/tot);
        }
    }
    "mlfull"=>{ // mlfull n N p q [p q ...]  : exhaustive exact ML over n-subsets of [N]; counts ML<p/q for each threshold; also # bad not on |k|_1<=7 relation
        let n:usize=a[2].parse().unwrap(); let nn:i64=a[3].parse().unwrap();
        let th:Vec<(i64,i64)>=a[4..].chunks(2).map(|c|(c[0].parse().unwrap(),c[1].parse().unwrap())).collect();
        let kl=ks(n,&[3,5,7]); let mut cnt=vec![0u64;th.len()]; let mut off=vec![0u64;th.len()];
        let mut tot:f64=1.0; for i in 0..n { tot*=(nn-i as i64) as f64/(i+1) as f64; }
        let mut v=vec![0i64;n];
        fn rec(pos:usize,start:i64,nn:i64,v:&mut Vec<i64>,th:&Vec<(i64,i64)>,kl:&Vec<Vec<i64>>,cnt:&mut Vec<u64>,off:&mut Vec<u64>){ let n=v.len();
            if pos==n { let f=ml(v);
                if lt(f,th[th.len()-1].0,th[th.len()-1].1) { let mut onrel=false; for k in kl { let mut s=0i64; for i in 0..n {s+=k[i]*v[i];} if s==0 {onrel=true;break;} }
                    for (i,&(p,qq)) in th.iter().enumerate() { if lt(f,p,qq) { cnt[i]+=1; if !onrel {off[i]+=1;} } } }
                return; }
            for x in start..=nn-(n-pos-1) as i64 { v[pos]=x; rec(pos+1,x+1,nn,v,th,kl,cnt,off); } }
        // thresholds must be ascending; test uses the largest
        rec(0,1,nn,&mut v,&th,&kl,&mut cnt,&mut off);
        for (i,&(p,qq)) in th.iter().enumerate() { println!("n={} N={} ML<{}/{}: count={} N*P={:.5} N^2*P={:.5} off-relation(|k|1<=7) count={}",n,nn,p,qq,cnt[i],nn as f64*cnt[i] as f64/tot,(nn*nn) as f64*cnt[i] as f64/tot,off[i]); }
    }
    "tri"=>{ // n=3 structural: candidates (relation |k|1=3): count ML<1/3 ; args N...
        for s in &a[2..] { let nn:i64=s.parse().unwrap(); let mut c:u64=0; let mut cand:u64=0;
            for x in 1..=nn { for y in x+1..=nn { for z in y+1..=nn {
                if z==x+y || y==2*x || z==2*x || z==2*y { cand+=1; let f=ml(&[x,y,z]); if lt(f,1,3) {c+=1;} }
            }}}
            let tot=(nn as f64)*((nn-1) as f64)*((nn-2) as f64)/6.0;
            println!("N={} candidates={} bad(ML<1/3)={} N*P={:.5}",nn,cand,c,nn as f64*c as f64/tot); }
    }
    "prim3"=>{ // prim3 N p q: list primitive triples u1<u2<u3<=N with ML<p/q
        let nn:i64=a[2].parse().unwrap(); let p:i64=a[3].parse().unwrap(); let qq:i64=a[4].parse().unwrap(); let mut c=0;
        for x in 1..=nn { for y in x+1..=nn { for z in y+1..=nn { if gcd(gcd(x as i128,y as i128),z as i128)!=1 {continue;}
            let f=ml(&[x,y,z]); if lt(f,p,qq) { c+=1; println!("{} {} {} ML={}/{}",x,y,z,f.0,f.1); } }}}
        println!("total primitive triples with ML<{}/{} and u3<={}: {}",p,qq,nn,c);
    }
    "stab"=>{ // permutations rho of the 4 coordinates with rho(W)=W, W=colspace of rows (1,0),(0,1),(1,1),(2,1)
        let r=[[1i64,0],[0,1],[1,1],[2,1]]; let mut cnt=0;
        for a0 in 0..4 { for a1 in 0..4 { for a2 in 0..4 { for a3 in 0..4 {
            let p=[a0,a1,a2,a3]; let mut seen=[false;4]; let mut ok=true; for &x in &p { if seen[x]{ok=false;} seen[x]=true; } if !ok {continue;}
            // need G with r[p[i]] = G r[i]; G determined by images of r0,r1 : G e1=r[p0], G e2=r[p1]
            let g=[[r[p[0]][0],r[p[1]][0]],[r[p[0]][1],r[p[1]][1]]];
            let mut good=true; for i in 0..4 { let x=g[0][0]*r[i][0]+g[0][1]*r[i][1]; let y=g[1][0]*r[i][0]+g[1][1]*r[i][1]; if [x,y]!=r[p[i]] {good=false;} }
            if good { cnt+=1; println!("stabilising permutation {:?}",p); } }}}}
        println!("stabiliser size {} => 24/{} = {} distinct subspaces W_sigma",cnt,cnt,24/cnt);
    }
    "controls"=>{ for v in [vec![1,2,3],vec![1,2,3,4],vec![1,3,4,7],vec![1,3,4,5],vec![1,2],vec![1,3,4],vec![2,3,5],vec![1,2,6]] { let f=ml(&v); println!("{:?} ML={}/{} = {:.6}",v,f.0,f.1,f.0 as f64/f.1 as f64); } }
    _=>{println!("?");}
    }
}
