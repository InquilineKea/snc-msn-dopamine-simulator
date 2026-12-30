"use strict";
const assert=require("node:assert/strict"),R=require("./run-compare.js");
function fixture(offset=0,probe=7){
 const samples=[1,2,null,4].map((v,i)=>({time_ms:offset+i+1,parameter_epoch:1,probe_id:probe,contact_index:2,specimen:"generated",probe_mV:v,extracellular_nM:v===null?null:v+offset}));
 return {schema:"spike-to-spine-recording/v1",sample_interval_ms:1,retained_samples:4,retained_first_ms:offset+1,retained_last_ms:offset+4,
 parameter_epochs:[{id:1,start_ms:offset+1,end_ms:offset+4,retained_first_ms:offset+1,retained_last_ms:offset+4,retained_samples:4,parameters:{connected:true},context:{phase:"live"}}],samples};
}
let a=R.validate(fixture()),b=R.validate(fixture(2));
let x=R.compare(a.epochs[0],b.epochs[0],"extracellular_nM");
assert.deepEqual(x.rows.map(r=>r.d),[2,2,null,2]);assert.equal(x.stats.delta.count,3);assert.equal(x.stats.delta.integral,2);assert.equal(x.stats.delta.intervals,1);
assert.equal(x.stats.a.mean,7/3);assert.equal(x.stats.a.peakTime,3);
x=R.compare(a.epochs[0],b.epochs[0],"extracellular_nM","absolute");assert.equal(x.rows.length,2);assert.equal(x.start,3);assert.equal(x.end,4);assert.deepEqual(x.rows.map(r=>r.d),[null,0]);
x=R.compare(a.epochs[0],R.validate(fixture(0,8)).epochs[0],"probe_mV");assert.ok(x.rows.every(r=>r.d===null&&!r.comparable));assert.equal(x.stats.delta.count,0);
assert.equal(R.compare(a.epochs[0],R.validate(fixture(100)).epochs[0],"extracellular_nM","absolute").rows.length,0);
for(const mutate of [r=>r.samples[2].time_ms++,r=>r.samples[2].parameter_epoch=2,r=>r.parameter_epochs[0].retained_samples=3,r=>r.sample_interval_ms=.1,r=>r.retained_first_ms++]){const r=fixture();mutate(r);assert.throws(()=>R.validate(r));}
console.log("Recording comparison: epoch, overlap, gap, integral, probe identity, and malformed sample tests passed.");
