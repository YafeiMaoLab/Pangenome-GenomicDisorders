"""Deterministic longest-first >=50% overlap suppression, per coordinate frame."""
import random


class Node:
    __slots__=('record','priority','left','right','maximum')
    def __init__(self,record,priority):
        self.record=record;self.priority=priority;self.left=None;self.right=None;self.maximum=record[2]


def refresh(node):
    node.maximum=max(node.record[2],node.left.maximum if node.left else -1,node.right.maximum if node.right else -1)
    return node


def insert(root,node):
    if root is None:return node
    if (node.record[1],node.record[0])<(root.record[1],root.record[0]):
        root.left=insert(root.left,node)
        if root.left.priority<root.priority:
            child=root.left;root.left=child.right;child.right=refresh(root);root=child
    else:
        root.right=insert(root.right,node)
        if root.right.priority<root.priority:
            child=root.right;root.right=child.left;child.left=refresh(root);root=child
    return refresh(root)


def matches(root,start,end):
    if root is None or root.maximum<=start:return
    yield from matches(root.left,start,end)
    uid,lo,hi=root.record
    if lo<end and hi>start:yield root.record
    if lo<end:yield from matches(root.right,start,end)


def suppress(records):
    """records=(ID,contig,start,end-exclusive). Return direct kept witnesses."""
    trees={};rng=random.Random(0);removed=[]
    for uid,contig,start,end in sorted(records,key=lambda x:(-(x[3]-x[2]),x[0],x[1],x[2])):
        if end<=start:raise ValueError('Empty/invalid interval')
        blockers=[]
        for other,lo,hi in matches(trees.get(contig),start,end):
            overlap=min(end,hi)-max(start,lo)
            if 2*overlap>=end-start:blockers.append((other,lo,hi,overlap))
        if blockers:
            keeper,lo,hi,overlap=min(blockers,key=lambda x:(-(x[2]-x[1]),x[0]))
            removed.append(dict(removed_TR=uid,kept_TR=keeper,contig=contig,removed_start=start,removed_end=end,kept_start=lo,kept_end=hi,overlap_bp=overlap,shorter_fraction=overlap/(end-start)))
        else:trees[contig]=insert(trees.get(contig),Node((uid,start,end),rng.random()))
    return removed
