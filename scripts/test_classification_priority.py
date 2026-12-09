#!/usr/bin/env python3
"""Policy regression tests; fixtures do not assert mathematical progress."""
from copy import deepcopy
import json
from pathlib import Path
import unittest
from check_classification_priority import validate

class PriorityTests(unittest.TestCase):
    def setUp(self):
        self.state={'primary_goal':'complete_classification',
                    'priority_policy':{'mode':'classification_first'},
                    'project_status':'active','next_task_id':'C',
                    'task_order':['C','A'],
                    'progress':{'revision':7},
                    'tasks':[
                        {'id':'C','status':'ready','role':'classification','alternative_task_ids':[]},
                        {'id':'A','status':'planned','role':'classification_dependency'},
                        {'id':'P','status':'planned','role':'deferred_publication'},
                        {'id':'F','status':'planned','role':'deferred_formalization'}]}
    def task(self, ident):
        return next(t for t in self.state['tasks'] if t['id']==ident)
    def test_current_repository_state(self):
        path=Path(__file__).resolve().parents[1]/'research/STATE.json'
        validate(json.loads(path.read_text(encoding='utf-8')))
    def test_valid_fixture_does_not_mutate_progress(self):
        before=deepcopy(self.state)
        validate(self.state)
        self.assertEqual(self.state,before)
    def test_publication_cannot_be_selected(self):
        self.task('P')['status']='ready'; self.state['next_task_id']='P'
        with self.assertRaises(ValueError): validate(self.state)
    def test_deferred_cannot_enter_order(self):
        self.state['task_order'].append('F')
        with self.assertRaises(ValueError): validate(self.state)
    def test_deferred_cannot_be_fallback(self):
        self.task('C')['alternative_task_ids']=['P']
        with self.assertRaises(ValueError): validate(self.state)
    def test_needed_audit_can_be_activated(self):
        self.task('A')['status']='ready'; self.state['next_task_id']='A'
        validate(self.state)
    def test_planned_cannot_be_selected(self):
        self.state['next_task_id']='A'
        with self.assertRaises(ValueError): validate(self.state)
    def test_unknown_route_rejected(self):
        self.task('C')['alternative_task_ids']=['missing']
        with self.assertRaises(ValueError): validate(self.state)

if __name__=='__main__':
    unittest.main(verbosity=2)
